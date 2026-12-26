#![forbid(unsafe_code)]

//! Wave 98D: Zero-dependency Rust implementation of:
//! - Deterministic SplitMix64 PRNG and prime-order E(F_p) curve generator
//! - GF(2) Gaussian-XOR linear system solver (Panel 1A)
//! - Exact bit-blasted Tseitin CNF builder for windowed-2 projective [k]G = Q over F_p
//! - Full 2-watched-literal 1-UIP CDCL SAT solver (Panels 1B, 2, 3A, 4)
//! - Bit-packed Degree-1/Degree-2 Boolean ANF & Walsh-Hadamard correlation engine (Panel 3B)
//! - W=16 negation Pollard rho baseline solver (Panel 4)

use std::time::Instant;

// ============================================================================
// 1. Deterministic SplitMix64 PRNG
// ============================================================================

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

    pub fn gen_range(&mut self, bound: u64) -> u64 {
        debug_assert!(bound > 0);
        let threshold = bound.wrapping_neg() % bound;
        loop {
            let r = self.next_u64();
            if r >= threshold {
                return r % bound;
            }
        }
    }
}

// ============================================================================
// 2. Exact Prime-Field F_p and Prime-Order Elliptic Curve E(F_p)
// ============================================================================

#[inline]
pub fn mod_add(a: u64, b: u64, p: u64) -> u64 {
    let s = u128::from(a) + u128::from(b);
    (s % u128::from(p)) as u64
}

#[inline]
pub fn mod_sub(a: u64, b: u64, p: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        p - (b - a)
    }
}

#[inline]
pub fn mod_mul(a: u64, b: u64, p: u64) -> u64 {
    ((u128::from(a) * u128::from(b)) % u128::from(p)) as u64
}

pub fn mod_pow(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut acc = 1u64 % p;
    base %= p;
    while exp > 0 {
        if exp & 1 == 1 {
            acc = mod_mul(acc, base, p);
        }
        base = mod_mul(base, base, p);
        exp >>= 1;
    }
    acc
}

pub fn mod_inv(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return None;
    }
    let (mut t, mut new_t) = (0i128, 1i128);
    let (mut r, mut new_r) = (i128::from(p), i128::from(a));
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
        t += i128::from(p);
    }
    Some(t as u64)
}

pub fn is_prime(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    for &small in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if n == small {
            return true;
        }
        if n.is_multiple_of(small) {
            return false;
        }
    }
    let mut d = n - 1;
    let mut s = 0u32;
    while d & 1 == 0 {
        d >>= 1;
        s += 1;
    }
    for &a in &[2u64, 325, 9375, 28178, 450775, 9780504, 1795265022] {
        if a % n == 0 {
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

pub fn bit_len(n: u64) -> usize {
    if n == 0 {
        0
    } else {
        (64 - n.leading_zeros()) as usize
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Point {
    pub inf: bool,
    pub x: u64,
    pub y: u64,
}

impl Point {
    pub const INF: Point = Point {
        inf: true,
        x: 0,
        y: 0,
    };

    pub fn affine(x: u64, y: u64) -> Self {
        Self { inf: false, x, y }
    }
}

#[derive(Clone, Debug)]
pub struct Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub gen: Point,
    pub p_bits: usize,
    pub n_bits: usize,
}

impl Curve {
    pub fn is_on_curve(&self, pt: Point) -> bool {
        if pt.inf {
            return true;
        }
        let lhs = mod_mul(pt.y, pt.y, self.p);
        let x2 = mod_mul(pt.x, pt.x, self.p);
        let x3 = mod_mul(x2, pt.x, self.p);
        let rhs = mod_add(mod_add(x3, mod_mul(self.a, pt.x, self.p), self.p), self.b, self.p);
        lhs == rhs
    }

    pub fn neg(&self, pt: Point) -> Point {
        if pt.inf || pt.y == 0 {
            pt
        } else {
            Point::affine(pt.x, self.p - pt.y)
        }
    }

    pub fn add(&self, p1: Point, p2: Point) -> Point {
        if p1.inf {
            return p2;
        }
        if p2.inf {
            return p1;
        }
        if p1.x == p2.x {
            if mod_add(p1.y, p2.y, self.p) == 0 {
                return Point::INF;
            }
            let num = mod_add(
                mod_mul(3, mod_mul(p1.x, p1.x, self.p), self.p),
                self.a,
                self.p,
            );
            let den = mod_add(p1.y, p1.y, self.p);
            let Some(inv) = mod_inv(den, self.p) else {
                return Point::INF;
            };
            let lam = mod_mul(num, inv, self.p);
            let x3 = mod_sub(mod_mul(lam, lam, self.p), mod_add(p1.x, p1.x, self.p), self.p);
            let y3 = mod_sub(mod_mul(lam, mod_sub(p1.x, x3, self.p), self.p), p1.y, self.p);
            return Point::affine(x3, y3);
        }
        let num = mod_sub(p2.y, p1.y, self.p);
        let den = mod_sub(p2.x, p1.x, self.p);
        let inv = mod_inv(den, self.p).expect("distinct x coordinates have nonzero diff");
        let lam = mod_mul(num, inv, self.p);
        let x3 = mod_sub(mod_mul(lam, lam, self.p), mod_add(p1.x, p2.x, self.p), self.p);
        let y3 = mod_sub(mod_mul(lam, mod_sub(p1.x, x3, self.p), self.p), p1.y, self.p);
        Point::affine(x3, y3)
    }

    pub fn scalar_mul(&self, mut k: u64, mut base: Point) -> Point {
        let mut acc = Point::INF;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, base);
            }
            base = self.add(base, base);
            k >>= 1;
        }
        acc
    }
}

/// Fast exact point counting over F_p using a precomputed quadratic-residue table.
fn build_qr_table(p: u64) -> Vec<u8> {
    let mut table = vec![0u8; p as usize];
    table[0] = 1;
    let half = (p - 1) / 2;
    for y in 1..=half {
        let sq = ((u128::from(y) * u128::from(y)) % u128::from(p)) as usize;
        table[sq] = 2;
    }
    table
}

fn count_curve_order(p: u64, a: u64, b: u64, qr: &[u8]) -> u64 {
    let mut order = 1u64; // point at infinity
    let p_u128 = u128::from(p);
    let a_u128 = u128::from(a);
    let b_u128 = u128::from(b);
    for x in 0..p {
        let xu = u128::from(x);
        let rhs = ((xu * xu % p_u128) * xu + a_u128 * xu + b_u128) % p_u128;
        order += u64::from(qr[rhs as usize]);
    }
    order
}

/// Deterministic prime-order curve generator for target bitwidth `bits` (4..=18).
/// Guarantees:
/// - `p` is prime with `bit_len(p) == bits` (and `p >= 11` for `bits == 4`)
/// - `order = #E(F_p)` is prime, `order != p` (non-anomalous), `order != p + 1` (non-supersingular)
/// - `bit_len(order) == bits` so scalar bitwidth matches field bitwidth cleanly.
pub fn generate_prime_order_curve(bits: usize, rng: &mut SplitMix64, used_primes: &mut Vec<u64>) -> Curve {
    assert!((4..=18).contains(&bits));
    let lo = if bits == 4 {
        11u64
    } else if bits <= 6 {
        (1u64 << (bits - 1)) + 1
    } else {
        // Pick primes in the upper ~35% of [2^(b-1), 2^b) so MSB bit marginals are healthy.
        let base = 1u64 << (bits - 1);
        base + (base / 4)
    };
    let hi = (1u64 << bits) - 1;

    for _attempt_p in 0..4096 {
        let mut cand = lo + rng.gen_range(hi - lo + 1);
        cand |= 1;
        if cand > hi {
            cand -= 2;
        }
        while cand <= hi && !is_prime(cand) {
            cand += 2;
        }
        if cand > hi || cand < 11 {
            continue;
        }
        // Avoid repeating the same prime when enough primes exist at this bitwidth.
        if bits >= 6 && used_primes.contains(&cand) {
            continue;
        }
        let p = cand;
        let qr = build_qr_table(p);
        for _attempt_ab in 0..256 {
            let a = 1 + rng.gen_range(p - 1);
            let b = 1 + rng.gen_range(p - 1);
            // Non-singular check: 4 a^3 + 27 b^2 != 0 mod p
            let a3 = mod_mul(mod_mul(a, a, p), a, p);
            let b2 = mod_mul(b, b, p);
            let disc = mod_add(mod_mul(4, a3, p), mod_mul(27, b2, p), p);
            if disc == 0 {
                continue;
            }
            let order = count_curve_order(p, a, b, &qr);
            if order == p || order == p + 1 || !is_prime(order) || bit_len(order) != bits {
                continue;
            }
            // Find deterministic generator point
            let mut gen = Point::INF;
            let start_x = rng.gen_range(p);
            for offset in 0..p {
                let x = (start_x + offset) % p;
                let rhs = mod_add(
                    mod_add(mod_mul(mod_mul(x, x, p), x, p), mod_mul(a, x, p), p),
                    b,
                    p,
                );
                if qr[rhs as usize] == 2 {
                    // Find square root of rhs mod p
                    let y = mod_sqrt(rhs, p).expect("qr==2 guarantees sqrt");
                    if y != 0 {
                        gen = Point::affine(x, y);
                        break;
                    }
                }
            }
            if gen.inf {
                continue;
            }
            let curve = Curve {
                p,
                a,
                b,
                order,
                gen,
                p_bits: bit_len(p),
                n_bits: bit_len(order),
            };
            debug_assert!(curve.is_on_curve(gen));
            debug_assert!(curve.scalar_mul(order, gen).inf);
            used_primes.push(p);
            return curve;
        }
    }
    panic!("failed to generate prime-order curve for bits={bits}");
}

fn mod_sqrt(n: u64, p: u64) -> Option<u64> {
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
    // Tonelli-Shanks
    let mut q = p - 1;
    let mut s = 0u32;
    while q & 1 == 0 {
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
    while t != 1 {
        let mut i = 1u32;
        let mut tmp = mod_mul(t, t, p);
        while tmp != 1 {
            tmp = mod_mul(tmp, tmp, p);
            i += 1;
        }
        let b = mod_pow(c, 1u64 << (m - i - 1), p);
        m = i;
        c = mod_mul(b, b, p);
        t = mod_mul(t, c, p);
        r = mod_mul(r, b, p);
    }
    Some(r)
}

// ============================================================================
// 3. Panel 1A: Zero-Dependency GF(2) Gaussian-XOR Elimination Engine
// ============================================================================

#[derive(Clone, Debug)]
pub struct XorSatResult {
    pub n: usize,
    pub solved: bool,
    pub verified: bool,
    pub row_ops: u64,
    pub bit_ops: u64,
    pub wall_us: u64,
}

/// Generate a random full-rank n x n GF(2) linear system A*x = b (n <= 60) with planted x_true.
pub fn generate_full_rank_gf2_system(n: usize, rng: &mut SplitMix64) -> (Vec<u64>, u64, u64) {
    assert!((1..=60).contains(&n));
    let mask = (1u64 << n) - 1;
    let mut rows = Vec::with_capacity(n);
    let mut basis = vec![0u64; n]; // pivot basis for incremental independence check

    while rows.len() < n {
        let raw = rng.next_u64() & mask;
        if raw == 0 {
            continue;
        }
        let mut v = raw;
        for (col, &b) in basis.iter().enumerate() {
            if (v >> col) & 1 == 1 {
                if b != 0 {
                    v ^= b;
                } else {
                    basis[col] = v;
                    rows.push(raw);
                    break;
                }
            }
        }
    }
    let x_true = rng.next_u64() & mask;
    let mut rhs = 0u64;
    for (i, &row) in rows.iter().enumerate() {
        if (row & x_true).count_ones() & 1 == 1 {
            rhs |= 1u64 << i;
        }
    }
    (rows, rhs, x_true)
}

/// Solve full-rank n x n GF(2) linear system A*x = b via Gaussian-XOR elimination.
pub fn solve_gf2_xorsat(n: usize, rows: &[u64], rhs: u64) -> (Option<u64>, u64, u64) {
    let mut a = rows.to_vec();
    let mut b = vec![0u8; n];
    for (i, bi) in b.iter_mut().enumerate() {
        *bi = ((rhs >> i) & 1) as u8;
    }
    let mut row_ops = 0u64;
    let mut bit_ops = 0u64;

    // Gauss-Jordan elimination to RREF
    for col in 0..n {
        let mut pivot = None;
        for (r, &ar) in a.iter().enumerate().skip(col) {
            bit_ops += 1;
            if (ar >> col) & 1 == 1 {
                pivot = Some(r);
                break;
            }
        }
        let Some(p) = pivot else {
            return (None, row_ops, bit_ops);
        };
        if p != col {
            a.swap(col, p);
            b.swap(col, p);
            row_ops += 1;
            bit_ops += n as u64;
        }
        let prow = a[col];
        let prhs = b[col];
        for r in 0..n {
            if r != col && ((a[r] >> col) & 1 == 1) {
                a[r] ^= prow;
                b[r] ^= prhs;
                row_ops += 1;
                bit_ops += (n + 1) as u64;
            }
        }
    }
    let mut sol = 0u64;
    for (col, &bi) in b.iter().enumerate() {
        if bi & 1 == 1 {
            sol |= 1u64 << col;
        }
    }
    (Some(sol), row_ops, bit_ops)
}

pub fn verify_gf2_solution(rows: &[u64], rhs: u64, x: u64) -> bool {
    for (i, &row) in rows.iter().enumerate() {
        let lhs_bit = ((row & x).count_ones() & 1) as u64;
        let rhs_bit = (rhs >> i) & 1;
        if lhs_bit != rhs_bit {
            return false;
        }
    }
    true
}

// ============================================================================
// 4. Exact Tseitin CNF Circuit Builder for [k]G = Q over E(F_p)
// ============================================================================

/// Literal encoding: `lit = (var << 1) | neg_flag` (`0` = positive, `1` = negated).
#[inline]
pub fn lit_pos(var: u32) -> u32 {
    var << 1
}

#[inline]
pub fn lit_neg(var: u32) -> u32 {
    (var << 1) | 1
}

#[inline]
pub fn lit_not(lit: u32) -> u32 {
    lit ^ 1
}

#[inline]
pub fn lit_var(lit: u32) -> usize {
    (lit >> 1) as usize
}

#[inline]
pub fn lit_is_neg(lit: u32) -> bool {
    (lit & 1) == 1
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Wire {
    Const(bool),
    Lit(u32),
}

impl Wire {
    #[inline]
    pub fn inv(self) -> Self {
        match self {
            Wire::Const(b) => Wire::Const(!b),
            Wire::Lit(l) => Wire::Lit(lit_not(l)),
        }
    }
}

#[derive(Clone, Debug)]
pub struct CnfFormula {
    pub num_vars: usize,
    pub clause_lits: Vec<u32>,
    pub clause_starts: Vec<u32>,
    pub key_vars: Vec<u32>,
    pub gate_count: usize,
    pub and_gates: usize,
    pub xor_gates: usize,
    pub mux_gates: usize,
    pub fa_gates: usize,
}

impl CnfFormula {
    #[inline]
    pub fn num_clauses(&self) -> usize {
        self.clause_starts.len().saturating_sub(1)
    }

    #[inline]
    pub fn clause(&self, idx: usize) -> &[u32] {
        let s = self.clause_starts[idx] as usize;
        let e = self.clause_starts[idx + 1] as usize;
        &self.clause_lits[s..e]
    }
}

pub struct TseitinBuilder {
    num_vars: u32,
    clause_lits: Vec<u32>,
    clause_starts: Vec<u32>,
    pub gate_count: usize,
    pub and_gates: usize,
    pub xor_gates: usize,
    pub mux_gates: usize,
    pub fa_gates: usize,
    unsat_flag: bool,
}

impl Default for TseitinBuilder {
    fn default() -> Self {
        Self::new()
    }
}

impl TseitinBuilder {
    pub fn new() -> Self {
        Self {
            num_vars: 0,
            clause_lits: Vec::with_capacity(4096),
            clause_starts: vec![0],
            gate_count: 0,
            and_gates: 0,
            xor_gates: 0,
            mux_gates: 0,
            fa_gates: 0,
            unsat_flag: false,
        }
    }

    pub fn fresh_var(&mut self) -> u32 {
        let v = self.num_vars;
        self.num_vars += 1;
        v
    }

    pub fn fresh_wire(&mut self) -> Wire {
        Wire::Lit(lit_pos(self.fresh_var()))
    }

    #[inline]
    pub fn add_clause(&mut self, lits: &[u32]) {
        self.clause_lits.extend_from_slice(lits);
        self.clause_starts.push(self.clause_lits.len() as u32);
    }

    pub fn assert_wire(&mut self, w: Wire, val: bool) {
        match w {
            Wire::Const(c) => {
                if c != val {
                    self.unsat_flag = true;
                    self.add_clause(&[]);
                }
            }
            Wire::Lit(l) => {
                self.add_clause(&[if val { l } else { lit_not(l) }]);
            }
        }
    }

    pub fn and(&mut self, a: Wire, b: Wire) -> Wire {
        match (a, b) {
            (Wire::Const(false), _) | (_, Wire::Const(false)) => Wire::Const(false),
            (Wire::Const(true), w) | (w, Wire::Const(true)) => w,
            (Wire::Lit(la), Wire::Lit(lb)) => {
                if la == lb {
                    return Wire::Lit(la);
                }
                if la == lit_not(lb) {
                    return Wire::Const(false);
                }
                let y = lit_pos(self.fresh_var());
                self.gate_count += 1;
                self.and_gates += 1;
                self.add_clause(&[lit_not(la), lit_not(lb), y]);
                self.add_clause(&[la, lit_not(y)]);
                self.add_clause(&[lb, lit_not(y)]);
                Wire::Lit(y)
            }
        }
    }

    pub fn or(&mut self, a: Wire, b: Wire) -> Wire {
        self.and(a.inv(), b.inv()).inv()
    }

    pub fn xor(&mut self, a: Wire, b: Wire) -> Wire {
        match (a, b) {
            (Wire::Const(false), w) | (w, Wire::Const(false)) => w,
            (Wire::Const(true), w) | (w, Wire::Const(true)) => w.inv(),
            (Wire::Lit(la), Wire::Lit(lb)) => {
                if la == lb {
                    return Wire::Const(false);
                }
                if la == lit_not(lb) {
                    return Wire::Const(true);
                }
                let y = lit_pos(self.fresh_var());
                self.gate_count += 1;
                self.xor_gates += 1;
                self.add_clause(&[lit_not(la), lit_not(lb), lit_not(y)]);
                self.add_clause(&[la, lb, lit_not(y)]);
                self.add_clause(&[la, lit_not(lb), y]);
                self.add_clause(&[lit_not(la), lb, y]);
                Wire::Lit(y)
            }
        }
    }

    /// 2-to-1 MUX: returns `if sel { t_val } else { f_val }`.
    pub fn mux(&mut self, sel: Wire, t_val: Wire, f_val: Wire) -> Wire {
        if t_val == f_val {
            return t_val;
        }
        match sel {
            Wire::Const(true) => t_val,
            Wire::Const(false) => f_val,
            Wire::Lit(s) => match (t_val, f_val) {
                (Wire::Const(true), Wire::Const(false)) => Wire::Lit(s),
                (Wire::Const(false), Wire::Const(true)) => Wire::Lit(lit_not(s)),
                (Wire::Const(false), f) => self.and(Wire::Lit(lit_not(s)), f),
                (t, Wire::Const(false)) => self.and(Wire::Lit(s), t),
                (Wire::Const(true), f) => self.or(Wire::Lit(s), f),
                (t, Wire::Const(true)) => self.or(Wire::Lit(lit_not(s)), t),
                (Wire::Lit(lt), Wire::Lit(lf)) => {
                    let y = lit_pos(self.fresh_var());
                    self.gate_count += 1;
                    self.mux_gates += 1;
                    self.add_clause(&[lit_not(s), lit_not(lt), y]);
                    self.add_clause(&[lit_not(s), lt, lit_not(y)]);
                    self.add_clause(&[s, lit_not(lf), y]);
                    self.add_clause(&[s, lf, lit_not(y)]);
                    // Consensus clauses preserve propagation when lt == lf dynamically.
                    self.add_clause(&[lit_not(lt), lit_not(lf), y]);
                    self.add_clause(&[lt, lf, lit_not(y)]);
                    Wire::Lit(y)
                }
            },
        }
    }

    pub fn mux_vec(&mut self, sel: Wire, t_vec: &[Wire], f_vec: &[Wire]) -> Vec<Wire> {
        debug_assert_eq!(t_vec.len(), f_vec.len());
        t_vec
            .iter()
            .zip(f_vec.iter())
            .map(|(&t, &f)| self.mux(sel, t, f))
            .collect()
    }

    /// Direct 2-variable Full Adder `(sum, cout)` for `(a, b, cin)`.
    pub fn full_adder(&mut self, a: Wire, b: Wire, cin: Wire) -> (Wire, Wire) {
        if let Wire::Const(false) = cin {
            return (self.xor(a, b), self.and(a, b));
        }
        if let Wire::Const(true) = cin {
            return (self.xor(a, b).inv(), self.or(a, b));
        }
        if let Wire::Const(_) = a {
            return self.full_adder(b, cin, a);
        }
        if let Wire::Const(_) = b {
            return self.full_adder(a, cin, b);
        }
        let (Wire::Lit(la), Wire::Lit(lb), Wire::Lit(lc)) = (a, b, cin) else {
            unreachable!()
        };
        let sum = lit_pos(self.fresh_var());
        let cout = lit_pos(self.fresh_var());
        self.gate_count += 2;
        self.fa_gates += 1;
        // sum = la ^ lb ^ lc (8 clauses)
        self.add_clause(&[la, lb, lc, lit_not(sum)]);
        self.add_clause(&[la, lit_not(lb), lit_not(lc), lit_not(sum)]);
        self.add_clause(&[lit_not(la), lb, lit_not(lc), lit_not(sum)]);
        self.add_clause(&[lit_not(la), lit_not(lb), lc, lit_not(sum)]);
        self.add_clause(&[lit_not(la), lit_not(lb), lit_not(lc), sum]);
        self.add_clause(&[lit_not(la), lb, lc, sum]);
        self.add_clause(&[la, lit_not(lb), lc, sum]);
        self.add_clause(&[la, lb, lit_not(lc), sum]);
        // cout = maj(la, lb, lc) (6 clauses)
        self.add_clause(&[lit_not(la), lit_not(lb), cout]);
        self.add_clause(&[lit_not(la), lit_not(lc), cout]);
        self.add_clause(&[lit_not(lb), lit_not(lc), cout]);
        self.add_clause(&[la, lb, lit_not(cout)]);
        self.add_clause(&[la, lc, lit_not(cout)]);
        self.add_clause(&[lb, lc, lit_not(cout)]);
        (Wire::Lit(sum), Wire::Lit(cout))
    }

    pub fn const_bits(val: u64, width: usize) -> Vec<Wire> {
        (0..width)
            .map(|i| Wire::Const(((val >> i) & 1) == 1))
            .collect()
    }

    /// Add two `w`-bit vectors returning `(w-bit sum, carry_out)`.
    pub fn add_bits(&mut self, a: &[Wire], b: &[Wire]) -> (Vec<Wire>, Wire) {
        debug_assert_eq!(a.len(), b.len());
        let mut sum = Vec::with_capacity(a.len());
        let mut carry = Wire::Const(false);
        for (&ai, &bi) in a.iter().zip(b.iter()) {
            let (s, c) = self.full_adder(ai, bi, carry);
            sum.push(s);
            carry = c;
        }
        (sum, carry)
    }

    /// Subtract `b` from `a` using two's complement (`a + ~b + 1`), returning `(diff, no_borrow)`.
    /// `no_borrow == true` iff `a >= b`.
    pub fn sub_bits(&mut self, a: &[Wire], b: &[Wire]) -> (Vec<Wire>, Wire) {
        debug_assert_eq!(a.len(), b.len());
        let mut diff = Vec::with_capacity(a.len());
        let mut carry = Wire::Const(true);
        for (&ai, &bi) in a.iter().zip(b.iter()) {
            let (s, c) = self.full_adder(ai, bi.inv(), carry);
            diff.push(s);
            carry = c;
        }
        (diff, carry)
    }

    /// Conditional mod-p reduction of a `(b+1)`-bit value `< 2p` into `b` bits `< p`.
    pub fn reduce_once(&mut self, val_bp1: &[Wire], p: u64, b: usize) -> Vec<Wire> {
        debug_assert_eq!(val_bp1.len(), b + 1);
        let p_bits = Self::const_bits(p, b + 1);
        let (diff, ge_p) = self.sub_bits(val_bp1, &p_bits);
        self.mux_vec(ge_p, &diff[..b], &val_bp1[..b])
    }

    fn is_const_zero(v: &[Wire]) -> bool {
        v.iter().all(|&w| w == Wire::Const(false))
    }

    fn const_u64_val(v: &[Wire]) -> Option<u64> {
        let mut acc = 0u64;
        for (i, &w) in v.iter().enumerate() {
            match w {
                Wire::Const(true) => acc |= 1u64 << i,
                Wire::Const(false) => {}
                Wire::Lit(_) => return None,
            }
        }
        Some(acc)
    }

    /// `(a + b) mod p` for `a, b < p` (`b`-bit vectors).
    pub fn fp_add(&mut self, a: &[Wire], b: &[Wire], p: u64) -> Vec<Wire> {
        if Self::is_const_zero(a) {
            return b.to_vec();
        }
        if Self::is_const_zero(b) {
            return a.to_vec();
        }
        if let (Some(va), Some(vb)) = (Self::const_u64_val(a), Self::const_u64_val(b)) {
            return Self::const_bits(mod_add(va, vb, p), a.len());
        }
        let w = a.len();
        let (mut sum, carry) = self.add_bits(a, b);
        sum.push(carry);
        self.reduce_once(&sum, p, w)
    }

    /// `(a - b) mod p` for `a, b < p` (`b`-bit vectors).
    pub fn fp_sub(&mut self, a: &[Wire], b: &[Wire], p: u64) -> Vec<Wire> {
        if Self::is_const_zero(b) {
            return a.to_vec();
        }
        if let (Some(va), Some(vb)) = (Self::const_u64_val(a), Self::const_u64_val(b)) {
            return Self::const_bits(mod_sub(va, vb, p), a.len());
        }
        let w = a.len();
        let (diff, ge) = self.sub_bits(a, b);
        let p_bits = Self::const_bits(p, w);
        let (diff_plus_p, _) = self.add_bits(&diff, &p_bits);
        self.mux_vec(ge, &diff, &diff_plus_p)
    }

    /// `(2 * a) mod p` for `a < p`.
    pub fn fp_dbl(&mut self, a: &[Wire], p: u64) -> Vec<Wire> {
        if Self::is_const_zero(a) {
            return a.to_vec();
        }
        if let Some(va) = Self::const_u64_val(a) {
            return Self::const_bits(mod_add(va, va, p), a.len());
        }
        let w = a.len();
        let mut shifted = Vec::with_capacity(w + 1);
        shifted.push(Wire::Const(false));
        shifted.extend_from_slice(a);
        self.reduce_once(&shifted, p, w)
    }

    /// Exact MSB-first shift-and-add modular multiplier `(u * v) mod p`.
    pub fn fp_mul(&mut self, u: &[Wire], v: &[Wire], p: u64) -> Vec<Wire> {
        let w = u.len();
        if Self::is_const_zero(u) || Self::is_const_zero(v) {
            return vec![Wire::Const(false); w];
        }
        if let Some(vu) = Self::const_u64_val(u) {
            if vu == 1 {
                return v.to_vec();
            }
            if let Some(vv) = Self::const_u64_val(v) {
                return Self::const_bits(mod_mul(vu, vv, p), w);
            }
            // Swap so constant operand drives the shift-and-add loop (skips zero bits!)
            return self.fp_mul(v, u, p);
        }
        if let Some(vv) = Self::const_u64_val(v) {
            if vv == 1 {
                return u.to_vec();
            }
        }
        let mut acc = vec![Wire::Const(false); w];
        for j in (0..w).rev() {
            if !Self::is_const_zero(&acc) {
                acc = self.fp_dbl(&acc, p);
            }
            let vj = v[j];
            if vj != Wire::Const(false) {
                let term: Vec<Wire> = u.iter().map(|&ui| self.and(vj, ui)).collect();
                acc = self.fp_add(&acc, &term, p);
            }
        }
        acc
    }

    /// Assert `a == b` bit-by-bit (adds `a_i <-> b_i` clauses directly).
    pub fn assert_eq_vec(&mut self, a: &[Wire], b: &[Wire]) {
        debug_assert_eq!(a.len(), b.len());
        for (&ai, &bi) in a.iter().zip(b.iter()) {
            let eq = self.xor(ai, bi).inv();
            self.assert_wire(eq, true);
        }
    }

    /// Returns wire true iff `vec != 0`.
    pub fn ne_zero(&mut self, v: &[Wire]) -> Wire {
        let mut acc = Wire::Const(false);
        for &w in v {
            acc = self.or(acc, w);
        }
        acc
    }

    /// Returns wire true iff unsigned `a < bound`.
    pub fn lt_const(&mut self, a: &[Wire], bound: u64) -> Wire {
        let b_bits = Self::const_bits(bound, a.len());
        let (_, ge) = self.sub_bits(a, &b_bits);
        ge.inv()
    }

    pub fn finish(self, key_vars: Vec<u32>) -> CnfFormula {
        CnfFormula {
            num_vars: self.num_vars as usize,
            clause_lits: self.clause_lits,
            clause_starts: self.clause_starts,
            key_vars,
            gate_count: self.gate_count,
            and_gates: self.and_gates,
            xor_gates: self.xor_gates,
            mux_gates: self.mux_gates,
            fa_gates: self.fa_gates,
        }
    }
}

/// Build the exact Tseitin CNF for `[k]G = Q` on prime-order `curve` using purely forward-functional
/// windowed-2 mixed projective F_p addition and canonical range `1 <= k <= N - 1`.
pub fn build_ec_scalarmul_cnf(curve: &Curve, target_q: Point) -> CnfFormula {
    assert!(!target_q.inf);
    let b_p = curve.p_bits;
    let b_n = curve.n_bits;
    let p = curve.p;
    let n = curve.order;

    let mut tb = TseitinBuilder::new();
    let mut key_vars = Vec::with_capacity(b_n);
    let mut k_wires = Vec::with_capacity(b_n);
    for _ in 0..b_n {
        let v = tb.fresh_var();
        key_vars.push(v);
        k_wires.push(Wire::Lit(lit_pos(v)));
    }

    // Enforce canonical scalar range: 1 <= k < N
    let k_nonzero = tb.ne_zero(&k_wires);
    tb.assert_wire(k_nonzero, true);
    let k_lt_n = tb.lt_const(&k_wires, n);
    tb.assert_wire(k_lt_n, true);

    // Helper: select a constant b_p-bit value from a 2-bit window (lo, hi) for d in {1,2,3}
    let select_3const = |tb: &mut TseitinBuilder, lo: Wire, hi: Wire, c1: u64, c2: u64, c3: u64| -> Vec<Wire> {
        let b1 = TseitinBuilder::const_bits(c1, b_p);
        let b2 = TseitinBuilder::const_bits(c2, b_p);
        let b3 = TseitinBuilder::const_bits(c3, b_p);
        let hi_branch = tb.mux_vec(lo, &b3, &b2);
        tb.mux_vec(hi, &hi_branch, &b1)
    };

    // Window 0 (k_0, k_1): exact constant initialization without any F_p multiplications
    let p1 = curve.gen;
    let p2 = curve.add(p1, p1);
    let p3 = curve.add(p2, p1);
    let k0 = k_wires[0];
    let k1 = if b_n > 1 { k_wires[1] } else { Wire::Const(false) };

    let mut acc_inf = tb.and(k0.inv(), k1.inv());
    let mut acc_x = select_3const(&mut tb, k0, k1, p1.x, p2.x, p3.x);
    let mut acc_y = select_3const(&mut tb, k0, k1, p1.y, p2.y, p3.y);
    let mut acc_z = TseitinBuilder::const_bits(1, b_p);

    // Subsequent 2-bit windows t = 1 .. ceil(b_n / 2)
    let num_windows = b_n.div_ceil(2);
    for t in 1..num_windows {
        let bit_lo = 2 * t;
        let bit_hi = 2 * t + 1;
        let lo = k_wires[bit_lo];
        let hi = if bit_hi < b_n {
            k_wires[bit_hi]
        } else {
            Wire::Const(false)
        };
        let active = tb.or(lo, hi);

        let shift = 1u64 << (2 * t);
        let q1 = curve.scalar_mul(shift % n, curve.gen);
        let q2 = curve.scalar_mul((2 * shift) % n, curve.gen);
        let q3 = curve.scalar_mul((3 * shift) % n, curve.gen);

        let (px, py) = if bit_hi < b_n {
            (
                select_3const(&mut tb, lo, hi, q1.x, q2.x, q3.x),
                select_3const(&mut tb, lo, hi, q1.y, q2.y, q3.y),
            )
        } else {
            (
                TseitinBuilder::const_bits(q1.x, b_p),
                TseitinBuilder::const_bits(q1.y, b_p),
            )
        };

        // Mixed projective addition: Acc(X1, Y1, Z1) + P(px, py, 1)
        let y2z1 = tb.fp_mul(&py, &acc_z, p);
        let u = tb.fp_sub(&y2z1, &acc_y, p);
        let x2z1 = tb.fp_mul(&px, &acc_z, p);
        let v = tb.fp_sub(&x2z1, &acc_x, p);
        let v2 = tb.fp_mul(&v, &v, p);
        let v3 = tb.fp_mul(&v2, &v, p);
        let u2 = tb.fp_mul(&u, &u, p);
        let u2z1 = tb.fp_mul(&u2, &acc_z, p);
        let v2x1 = tb.fp_mul(&v2, &acc_x, p);
        let two_v2x1 = tb.fp_dbl(&v2x1, p);
        let a_tmp = tb.fp_sub(&u2z1, &v3, p);
        let a_val = tb.fp_sub(&a_tmp, &two_v2x1, p);
        let x3 = tb.fp_mul(&v, &a_val, p);
        let v2x1_minus_a = tb.fp_sub(&v2x1, &a_val, p);
        let u_term = tb.fp_mul(&u, &v2x1_minus_a, p);
        let v3y1 = tb.fp_mul(&v3, &acc_y, p);
        let y3 = tb.fp_sub(&u_term, &v3y1, p);
        let z3 = tb.fp_mul(&v3, &acc_z, p);

        // If active: if acc_inf { (px, py, 1) } else { (x3, y3, z3) }, else keep Acc
        let one_vec = TseitinBuilder::const_bits(1, b_p);
        let active_x = tb.mux_vec(acc_inf, &px, &x3);
        let active_y = tb.mux_vec(acc_inf, &py, &y3);
        let active_z = tb.mux_vec(acc_inf, &one_vec, &z3);

        acc_x = tb.mux_vec(active, &active_x, &acc_x);
        acc_y = tb.mux_vec(active, &active_y, &acc_y);
        acc_z = tb.mux_vec(active, &active_z, &acc_z);
        acc_inf = tb.and(acc_inf, active.inv());
    }

    // Output constraints: Acc_final == Q in projective coordinates (and Z != 0, !inf)
    tb.assert_wire(acc_inf, false);
    let z_nz = tb.ne_zero(&acc_z);
    tb.assert_wire(z_nz, true);

    let xq_const = TseitinBuilder::const_bits(target_q.x, b_p);
    let yq_const = TseitinBuilder::const_bits(target_q.y, b_p);
    let xq_z = tb.fp_mul(&xq_const, &acc_z, p);
    let yq_z = tb.fp_mul(&yq_const, &acc_z, p);
    tb.assert_eq_vec(&acc_x, &xq_z);
    tb.assert_eq_vec(&acc_y, &yq_z);

    tb.finish(key_vars)
}

// ============================================================================
// 5. Zero-Dependency 2-Watched-Literal 1-UIP CDCL SAT Solver
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum DecisionMode {
    KeyFirst,
    PureVsids,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum SolveOutcome {
    Sat(Vec<bool>),
    Unsat,
    BudgetExceeded,
}

#[derive(Clone, Debug)]
pub struct CdclStats {
    pub outcome: SolveOutcome,
    pub conflicts: u64,
    pub decisions: u64,
    pub propagations: u64,
    pub clause_visits: u64,
    pub learned_clauses: u64,
    pub sum_learned_len: u64,
    pub root_forced_vars: usize,
    pub root_forced_k_bits: usize,
    pub wall_us: u64,
}

pub struct CdclSolver {
    num_vars: usize,
    clause_lits: Vec<u32>,
    clause_starts: Vec<u32>,
    // Flat intrusive watch lists: 3 contiguous allocations total (zero per-literal Vec churn!)
    w_head: Vec<u32>,
    w_clause: Vec<u32>,
    w_next: Vec<u32>,
    val: Vec<i8>,       // 0 = undef, 1 = true, -1 = false
    level: Vec<u32>,
    reason: Vec<u32>,   // u32::MAX = decision or root unit
    trail: Vec<u32>,
    trail_lim: Vec<usize>,
    qhead: usize,
    activity: Vec<f64>,
    var_inc: f64,
    phase: Vec<bool>,
    key_vars: Vec<u32>,
    seen: Vec<bool>,
    // stats
    conflicts: u64,
    decisions: u64,
    propagations: u64,
    clause_visits: u64,
    learned_clauses: u64,
    sum_learned_len: u64,
    ok: bool,
}

impl CdclSolver {
    pub fn from_cnf(cnf: &CnfFormula, extra_units: &[(u32, bool)]) -> Self {
        let n = cnf.num_vars;
        let nc = cnf.num_clauses();
        let mut solver = Self {
            num_vars: n,
            clause_lits: Vec::with_capacity(cnf.clause_lits.len() + 4096),
            clause_starts: {
                let mut v = Vec::with_capacity(nc + 512);
                v.push(0);
                v
            },
            w_head: vec![u32::MAX; 2 * n],
            w_clause: Vec::with_capacity(2 * nc + 1024),
            w_next: Vec::with_capacity(2 * nc + 1024),
            val: vec![0; n],
            level: vec![0; n],
            reason: vec![u32::MAX; n],
            trail: Vec::with_capacity(n),
            trail_lim: Vec::with_capacity(64),
            qhead: 0,
            activity: vec![0.0; n],
            var_inc: 1.0,
            phase: vec![false; n],
            key_vars: cnf.key_vars.clone(),
            seen: vec![false; n],
            conflicts: 0,
            decisions: 0,
            propagations: 0,
            clause_visits: 0,
            learned_clauses: 0,
            sum_learned_len: 0,
            ok: true,
        };
        for ci in 0..nc {
            if !solver.add_input_clause(cnf.clause(ci)) {
                solver.ok = false;
                break;
            }
        }
        if solver.ok {
            for &(var, polarity) in extra_units {
                let lit = if polarity { lit_pos(var) } else { lit_neg(var) };
                if !solver.enqueue(lit, u32::MAX) {
                    solver.ok = false;
                    break;
                }
            }
        }
        solver
    }

    #[inline]
    fn add_watch(&mut self, watch_lit: u32, cidx: u32) {
        let wl = watch_lit as usize;
        let nid = self.w_clause.len() as u32;
        self.w_clause.push(cidx);
        self.w_next.push(self.w_head[wl]);
        self.w_head[wl] = nid;
    }

    #[inline]
    fn lit_val(&self, lit: u32) -> i8 {
        Self::lit_val_slice(&self.val, lit)
    }

    #[inline]
    fn lit_val_slice(val: &[i8], lit: u32) -> i8 {
        let v = val[lit_var(lit)];
        if lit_is_neg(lit) { -v } else { v }
    }

    #[inline]
    fn current_level(&self) -> u32 {
        self.trail_lim.len() as u32
    }

    fn enqueue(&mut self, lit: u32, reason: u32) -> bool {
        let v = self.lit_val(lit);
        if v != 0 {
            return v == 1;
        }
        let var = lit_var(lit);
        self.val[var] = if lit_is_neg(lit) { -1 } else { 1 };
        self.phase[var] = !lit_is_neg(lit);
        self.level[var] = self.current_level();
        self.reason[var] = reason;
        self.trail.push(lit);
        true
    }

    fn add_input_clause(&mut self, cl: &[u32]) -> bool {
        if cl.is_empty() {
            return false;
        }
        if cl.len() == 1 {
            return self.enqueue(cl[0], u32::MAX);
        }
        let cidx = (self.clause_starts.len() - 1) as u32;
        self.clause_lits.extend_from_slice(cl);
        self.clause_starts.push(self.clause_lits.len() as u32);
        self.add_watch(lit_not(cl[0]), cidx);
        self.add_watch(lit_not(cl[1]), cidx);
        true
    }

    fn propagate(&mut self) -> Option<usize> {
        while self.qhead < self.trail.len() {
            let p = self.trail[self.qhead];
            self.qhead += 1;
            self.propagations += 1;

            let p_idx = p as usize;
            let false_lit = lit_not(p);
            let mut prev = u32::MAX;
            let mut cur = self.w_head[p_idx];

            while cur != u32::MAX {
                let cur_i = cur as usize;
                let next = self.w_next[cur_i];
                let cidx_u32 = self.w_clause[cur_i];
                let cidx = cidx_u32 as usize;
                self.clause_visits += 1;

                let s = self.clause_starts[cidx] as usize;
                let e = self.clause_starts[cidx + 1] as usize;
                let cl = &mut self.clause_lits[s..e];
                if cl[0] == false_lit {
                    cl.swap(0, 1);
                }
                let first = cl[0];
                if Self::lit_val_slice(&self.val, first) == 1 {
                    prev = cur;
                    cur = next;
                    continue;
                }
                let mut found = false;
                for k in 2..cl.len() {
                    if Self::lit_val_slice(&self.val, cl[k]) != -1 {
                        cl.swap(1, k);
                        let new_watch = lit_not(cl[1]) as usize;
                        // Unlink cur from p's list and relink onto new_watch (zero alloc!)
                        if prev == u32::MAX {
                            self.w_head[p_idx] = next;
                        } else {
                            self.w_next[prev as usize] = next;
                        }
                        self.w_next[cur_i] = self.w_head[new_watch];
                        self.w_head[new_watch] = cur;
                        found = true;
                        break;
                    }
                }
                if found {
                    cur = next;
                    continue;
                }
                if Self::lit_val_slice(&self.val, first) == -1 {
                    return Some(cidx);
                } else {
                    self.enqueue(first, cidx_u32);
                    prev = cur;
                    cur = next;
                }
            }
        }
        None
    }

    fn bump_var(&mut self, var: usize) {
        self.activity[var] += self.var_inc;
        if self.activity[var] > 1e100 {
            for a in &mut self.activity {
                *a *= 1e-100;
            }
            self.var_inc *= 1e-100;
        }
    }

    /// 1-UIP conflict analysis returning `(learned_clause, backjump_level)`.
    fn analyze(&mut self, confl_idx: usize) -> (Vec<u32>, u32) {
        let cur_lvl = self.current_level();
        let mut learnt = vec![0u32]; // slot 0 reserved for asserting 1-UIP literal
        let mut path_c = 0u32;
        let mut idx = self.trail.len();
        let mut p_lit = u32::MAX;
        let mut cidx = confl_idx;
        let mut to_clear = Vec::new();

        loop {
            let s = self.clause_starts[cidx] as usize;
            let e = self.clause_starts[cidx + 1] as usize;
            let start = if p_lit == u32::MAX { s } else { s + 1 };
            for pos in start..e {
                let q = self.clause_lits[pos];
                let v = lit_var(q);
                if !self.seen[v] && self.level[v] > 0 {
                    self.seen[v] = true;
                    to_clear.push(v);
                    self.bump_var(v);
                    if self.level[v] == cur_lvl {
                        path_c += 1;
                    } else {
                        learnt.push(q);
                    }
                }
            }
            // Step backward along trail to find next seen literal
            while {
                idx -= 1;
                !self.seen[lit_var(self.trail[idx])]
            } {}
            p_lit = self.trail[idx];
            let pv = lit_var(p_lit);
            self.seen[pv] = false;
            path_c -= 1;
            if path_c == 0 {
                break;
            }
            cidx = self.reason[pv] as usize;
        }
        learnt[0] = lit_not(p_lit);
        for v in to_clear {
            self.seen[v] = false;
        }

        let bt_level = if learnt.len() == 1 {
            0
        } else {
            let mut max_i = 1;
            let mut max_lvl = self.level[lit_var(learnt[1])];
            for (i, &lit) in learnt.iter().enumerate().skip(2) {
                let lvl = self.level[lit_var(lit)];
                if lvl > max_lvl {
                    max_lvl = lvl;
                    max_i = i;
                }
            }
            learnt.swap(1, max_i);
            max_lvl
        };
        self.var_inc *= 1.0 / 0.95;
        (learnt, bt_level)
    }

    fn backtrack(&mut self, target_level: u32) {
        let target = target_level as usize;
        if self.trail_lim.len() <= target {
            return;
        }
        let cut = self.trail_lim[target];
        while self.trail.len() > cut {
            let lit = self.trail.pop().unwrap();
            let v = lit_var(lit);
            self.val[v] = 0;
            self.reason[v] = u32::MAX;
        }
        self.qhead = cut;
        self.trail_lim.truncate(target);
    }

    fn pick_decision(&self, mode: DecisionMode) -> Option<u32> {
        match mode {
            DecisionMode::KeyFirst => {
                // Steel-man: decide unassigned key bits first (highest activity, deterministic tiebreak)
                let mut best: Option<(usize, f64)> = None;
                for &kv in &self.key_vars {
                    let v = kv as usize;
                    if self.val[v] == 0 {
                        let act = self.activity[v];
                        if best.is_none_or(|(_, ba)| act > ba) {
                            best = Some((v, act));
                        }
                    }
                }
                if let Some((v, _)) = best {
                    let pol = self.phase[v];
                    return Some(if pol { lit_pos(v as u32) } else { lit_neg(v as u32) });
                }
                // Fall back to any remaining unassigned internal variable
                for v in 0..self.num_vars {
                    if self.val[v] == 0 {
                        let pol = self.phase[v];
                        return Some(if pol { lit_pos(v as u32) } else { lit_neg(v as u32) });
                    }
                }
                None
            }
            DecisionMode::PureVsids => {
                let mut best: Option<(usize, f64)> = None;
                for v in 0..self.num_vars {
                    if self.val[v] == 0 {
                        let act = self.activity[v];
                        if best.is_none_or(|(_, ba)| act > ba) {
                            best = Some((v, act));
                        }
                    }
                }
                best.map(|(v, _)| {
                    let pol = self.phase[v];
                    if pol { lit_pos(v as u32) } else { lit_neg(v as u32) }
                })
            }
        }
    }

    pub fn solve(&mut self, mode: DecisionMode, max_conflicts: Option<u64>) -> CdclStats {
        let t0 = Instant::now();
        if !self.ok || self.propagate().is_some() {
            let root_forced_vars = self.trail.len();
            let root_forced_k_bits = self
                .key_vars
                .iter()
                .filter(|&&kv| self.val[kv as usize] != 0)
                .count();
            return CdclStats {
                outcome: SolveOutcome::Unsat,
                conflicts: 0,
                decisions: 0,
                propagations: self.propagations,
                clause_visits: self.clause_visits,
                learned_clauses: 0,
                sum_learned_len: 0,
                root_forced_vars,
                root_forced_k_bits,
                wall_us: t0.elapsed().as_micros() as u64,
            };
        }

        let root_forced_vars = self.trail.len();
        let root_forced_k_bits = self
            .key_vars
            .iter()
            .filter(|&&kv| self.val[kv as usize] != 0)
            .count();

        loop {
            if let Some(confl_idx) = self.propagate() {
                self.conflicts += 1;
                if self.current_level() == 0 {
                    return CdclStats {
                        outcome: SolveOutcome::Unsat,
                        conflicts: self.conflicts,
                        decisions: self.decisions,
                        propagations: self.propagations,
                        clause_visits: self.clause_visits,
                        learned_clauses: self.learned_clauses,
                        sum_learned_len: self.sum_learned_len,
                        root_forced_vars,
                        root_forced_k_bits,
                        wall_us: t0.elapsed().as_micros() as u64,
                    };
                }
                if max_conflicts.is_some_and(|cap| self.conflicts >= cap) {
                    return CdclStats {
                        outcome: SolveOutcome::BudgetExceeded,
                        conflicts: self.conflicts,
                        decisions: self.decisions,
                        propagations: self.propagations,
                        clause_visits: self.clause_visits,
                        learned_clauses: self.learned_clauses,
                        sum_learned_len: self.sum_learned_len,
                        root_forced_vars,
                        root_forced_k_bits,
                        wall_us: t0.elapsed().as_micros() as u64,
                    };
                }
                let (learnt, bt_level) = self.analyze(confl_idx);
                self.backtrack(bt_level);
                self.learned_clauses += 1;
                self.sum_learned_len += learnt.len() as u64;
                if learnt.len() == 1 {
                    let ok = self.enqueue(learnt[0], u32::MAX);
                    debug_assert!(ok);
                } else {
                    let cidx = (self.clause_starts.len() - 1) as u32;
                    let uip = learnt[0];
                    let w1 = learnt[1];
                    self.clause_lits.extend_from_slice(&learnt);
                    self.clause_starts.push(self.clause_lits.len() as u32);
                    self.add_watch(lit_not(uip), cidx);
                    self.add_watch(lit_not(w1), cidx);
                    let ok = self.enqueue(uip, cidx);
                    debug_assert!(ok);
                }
            } else {
                let Some(dec_lit) = self.pick_decision(mode) else {
                    let model: Vec<bool> = self.val.iter().map(|&v| v == 1).collect();
                    return CdclStats {
                        outcome: SolveOutcome::Sat(model),
                        conflicts: self.conflicts,
                        decisions: self.decisions,
                        propagations: self.propagations,
                        clause_visits: self.clause_visits,
                        learned_clauses: self.learned_clauses,
                        sum_learned_len: self.sum_learned_len,
                        root_forced_vars,
                        root_forced_k_bits,
                        wall_us: t0.elapsed().as_micros() as u64,
                    };
                };
                self.decisions += 1;
                self.trail_lim.push(self.trail.len());
                let ok = self.enqueue(dec_lit, u32::MAX);
                debug_assert!(ok);
            }
        }
    }
}

pub fn extract_key_from_model(key_vars: &[u32], model: &[bool]) -> u64 {
    let mut k = 0u64;
    for (i, &kv) in key_vars.iter().enumerate() {
        if model[kv as usize] {
            k |= 1u64 << i;
        }
    }
    k
}

pub fn verify_cnf_model(cnf: &CnfFormula, model: &[bool]) -> bool {
    for ci in 0..cnf.num_clauses() {
        let cl = cnf.clause(ci);
        let sat = cl.iter().any(|&lit| {
            let v = model[lit_var(lit)];
            if lit_is_neg(lit) { !v } else { v }
        });
        if !sat {
            return false;
        }
    }
    true
}

// ============================================================================
// 6. Panel 3B: Bit-Packed Boolean ANF / Walsh-Hadamard & Pairwise Correlations
// ============================================================================

/// Inverse standard normal CDF (Acklam's rational approximation, accuracy < 1.15e-9).
pub fn norm_inv_cdf(p: f64) -> f64 {
    assert!(p > 0.0 && p < 1.0);
    const A: [f64; 6] = [
        -3.969683028665376e+01,
        2.209460984245205e+02,
        -2.759285104469687e+02,
        1.383_577_518_672_69e+02,
        -3.066479806614716e+01,
        2.506628277459239e+00,
    ];
    const B: [f64; 5] = [
        -5.447609879822406e+01,
        1.615858368580409e+02,
        -1.556989798598866e+02,
        6.680131188771972e+01,
        -1.328068155288572e+01,
    ];
    const C: [f64; 6] = [
        -7.784894002430293e-03,
        -3.223964580411365e-01,
        -2.400758277161838e+00,
        -2.549732539343734e+00,
        4.374664141464968e+00,
        2.938163982698783e+00,
    ];
    const D: [f64; 4] = [
        7.784695709041462e-03,
        3.224671290700398e-01,
        2.445134137142996e+00,
        3.754408661907416e+00,
    ];
    let p_low = 0.02425;
    let p_high = 1.0 - p_low;
    if p < p_low {
        let q = (-2.0 * p.ln()).sqrt();
        (((((C[0] * q + C[1]) * q + C[2]) * q + C[3]) * q + C[4]) * q + C[5])
            / ((((D[0] * q + D[1]) * q + D[2]) * q + D[3]) * q + 1.0)
    } else if p <= p_high {
        let q = p - 0.5;
        let r = q * q;
        (((((A[0] * r + A[1]) * r + A[2]) * r + A[3]) * r + A[4]) * r + A[5]) * q
            / (((((B[0] * r + B[1]) * r + B[2]) * r + B[3]) * r + B[4]) * r + 1.0)
    } else {
        let q = (-2.0 * (1.0 - p).ln()).sqrt();
        -(((((C[0] * q + C[1]) * q + C[2]) * q + C[3]) * q + C[4]) * q + C[5])
            / ((((D[0] * q + D[1]) * q + D[2]) * q + D[3]) * q + 1.0)
    }
}

pub fn bonferroni_z_crit(alpha: f64, num_tests: usize) -> f64 {
    let tail = (alpha / (2.0 * (num_tests.max(1) as f64))).clamp(1e-15, 0.25);
    norm_inv_cdf(1.0 - tail)
}

#[derive(Clone, Debug)]
pub struct BitVecPacked {
    words: Vec<u64>,
    len: usize,
}

impl BitVecPacked {
    pub fn zeros(len: usize) -> Self {
        Self {
            words: vec![0u64; len.div_ceil(64)],
            len,
        }
    }

    #[inline]
    pub fn set(&mut self, idx: usize) {
        self.words[idx >> 6] |= 1u64 << (idx & 63);
    }

    #[inline]
    pub fn get(&self, idx: usize) -> bool {
        ((self.words[idx >> 6] >> (idx & 63)) & 1) == 1
    }

    #[inline]
    pub fn count_ones(&self) -> usize {
        self.words.iter().map(|w| w.count_ones() as usize).sum()
    }

    #[inline]
    pub fn dot_ones(&self, other: &Self) -> usize {
        self.words
            .iter()
            .zip(other.words.iter())
            .map(|(a, b)| (a & b).count_ones() as usize)
            .sum()
    }

    pub fn bitand(&self, other: &Self) -> Self {
        Self {
            words: self
                .words
                .iter()
                .zip(other.words.iter())
                .map(|(a, b)| a & b)
                .collect(),
            len: self.len,
        }
    }

    pub fn bitxor(&self, other: &Self) -> Self {
        Self {
            words: self
                .words
                .iter()
                .zip(other.words.iter())
                .map(|(a, b)| a ^ b)
                .collect(),
            len: self.len,
        }
    }
}

/// Exact centered phi correlation `r` and Miller-Madow bias-corrected MI (bits) between two binary vectors.
pub fn binary_corr_and_mi_bc(a: &BitVecPacked, b: &BitVecPacked) -> (f64, f64, f64) {
    let m = a.len as f64;
    let n11 = a.dot_ones(b) as f64;
    let na = a.count_ones() as f64;
    let nb = b.count_ones() as f64;
    let n10 = na - n11;
    let n01 = nb - n11;
    let n00 = m - na - nb + n11;

    let denom = (na * (m - na) * nb * (m - nb)).sqrt();
    let r = if denom > 0.0 {
        (m * n11 - na * nb) / denom
    } else {
        0.0
    };
    let z = r.abs() * m.sqrt();

    let mut mi = 0.0;
    let cells = [
        (n00, m - na, m - nb),
        (n01, m - na, nb),
        (n10, na, m - nb),
        (n11, na, nb),
    ];
    for (nij, row_sum, col_sum) in cells {
        if nij > 0.0 && row_sum > 0.0 && col_sum > 0.0 {
            let p_ij = nij / m;
            let p_ind = (row_sum / m) * (col_sum / m);
            mi += p_ij * (p_ij / p_ind).log2();
        }
    }
    // Miller-Madow bias correction for 2x2 table: df = (2-1)*(2-1) = 1
    let mi_bc = mi - 1.0 / (2.0 * m * std::f64::consts::LN_2);
    (r, z, mi_bc)
}

/// Exact Mann-Whitney U ROC-AUC for continuous scores against binary labels.
pub fn compute_auc(scores: &[f64], labels: &[bool]) -> f64 {
    let mut pairs: Vec<(f64, bool)> = scores
        .iter()
        .copied()
        .zip(labels.iter().copied())
        .collect();
    pairs.sort_by(|a, b| a.0.total_cmp(&b.0));

    let n_pos = labels.iter().filter(|&&l| l).count() as f64;
    let n_neg = (labels.len() as f64) - n_pos;
    if n_pos == 0.0 || n_neg == 0.0 {
        return 0.5;
    }

    let mut rank_sum_pos = 0.0;
    let mut i = 0usize;
    while i < pairs.len() {
        let mut j = i + 1;
        while j < pairs.len() && (pairs[j].0 - pairs[i].0).abs() <= 1e-15 {
            j += 1;
        }
        let avg_rank = 0.5 * ((i + 1 + j) as f64);
        for &(_, lbl) in &pairs[i..j] {
            if lbl {
                rank_sum_pos += avg_rank;
            }
        }
        i = j;
    }
    let u = rank_sum_pos - n_pos * (n_pos + 1.0) / 2.0;
    u / (n_pos * n_neg)
}

#[derive(Clone, Debug)]
pub struct AnfAuditMetrics {
    pub bits: usize,
    pub num_targets: usize,
    pub total_tests: usize,
    pub z_crit_curve: f64,
    pub max_z_deg1: f64,
    pub max_z_deg2_and: f64,
    pub max_z_deg2_xor: f64,
    pub max_z_overall: f64,
    pub bonferroni_hits_curve: usize,
    pub mean_mi_bc: f64,
    pub max_mi_bc: f64,
    pub max_abs_auc_minus_half: f64,
    pub lsb_abs_auc_minus_half: f64,
}

/// Run Panel 3B Boolean ANF / Walsh-Hadamard / degree-2 bit-clause & holdout AUC audit on `(k, x, y)` samples.
pub fn audit_bit_correlations(
    bits: usize,
    samples: &[(u64, u64, u64)],
    bonf_alpha: f64,
) -> AnfAuditMetrics {
    let m = samples.len();
    let mut k_vecs = vec![BitVecPacked::zeros(m); bits];
    let mut x_vecs = vec![BitVecPacked::zeros(m); bits];
    let mut y_vecs = vec![BitVecPacked::zeros(m); bits];

    for (idx, &(k, x, y)) in samples.iter().enumerate() {
        for b in 0..bits {
            if (k >> b) & 1 == 1 {
                k_vecs[b].set(idx);
            }
            if (x >> b) & 1 == 1 {
                x_vecs[b].set(idx);
            }
            if (y >> b) & 1 == 1 {
                y_vecs[b].set(idx);
            }
        }
    }

    let num_deg1 = 2 * bits * bits;
    let num_deg2_and = (bits * (bits - 1) / 2) * bits;
    let num_deg2_xor = bits * bits * bits;
    let total_tests = num_deg1 + num_deg2_and + num_deg2_xor;
    let z_crit = bonferroni_z_crit(bonf_alpha, total_tests);

    let mut max_z_deg1 = 0.0f64;
    let mut max_z_deg2_and = 0.0f64;
    let mut max_z_deg2_xor = 0.0f64;
    let mut bonf_hits = 0usize;
    let mut sum_mi_bc = 0.0f64;
    let mut max_mi_bc = f64::NEG_INFINITY;
    let mut mi_count = 0usize;

    // 1. Degree-1 linear / Walsh-Hadamard correlations + MI_bc
    for kv in &k_vecs {
        for cv in x_vecs.iter().chain(y_vecs.iter()) {
            let (_r, z, mi_bc) = binary_corr_and_mi_bc(cv, kv);
            if z > max_z_deg1 {
                max_z_deg1 = z;
            }
            if z >= z_crit {
                bonf_hits += 1;
            }
            sum_mi_bc += mi_bc;
            if mi_bc > max_mi_bc {
                max_mi_bc = mi_bc;
            }
            mi_count += 1;
        }
    }

    // 2. Degree-2 quadratic AND (x_i & x_j vs k_m)
    let mut deg2_and_feats = Vec::with_capacity(bits * (bits - 1) / 2);
    for i in 0..bits {
        for j in (i + 1)..bits {
            let prod = x_vecs[i].bitand(&x_vecs[j]);
            for kv in &k_vecs {
                let (_r, z, _) = binary_corr_and_mi_bc(&prod, kv);
                if z > max_z_deg2_and {
                    max_z_deg2_and = z;
                }
                if z >= z_crit {
                    bonf_hits += 1;
                }
            }
            deg2_and_feats.push(prod);
        }
    }

    // 3. Degree-2 cross-XOR (x_i ^ y_j vs k_m)
    let mut deg2_xor_feats = Vec::with_capacity(bits * bits);
    for xv in &x_vecs {
        for yv in &y_vecs {
            let xr = xv.bitxor(yv);
            for kv in &k_vecs {
                let (_r, z, _) = binary_corr_and_mi_bc(&xr, kv);
                if z > max_z_deg2_xor {
                    max_z_deg2_xor = z;
                }
                if z >= z_crit {
                    bonf_hits += 1;
                }
            }
            deg2_xor_feats.push(xr);
        }
    }

    // 4. 50/50 train/holdout linear + degree-2 bit predictor AUC across all b scalar bits
    let split = m / 2;
    let mut all_feats: Vec<&BitVecPacked> = Vec::with_capacity(2 * bits + deg2_and_feats.len() + deg2_xor_feats.len());
    for v in &x_vecs {
        all_feats.push(v);
    }
    for v in &y_vecs {
        all_feats.push(v);
    }
    for v in &deg2_and_feats {
        all_feats.push(v);
    }
    for v in &deg2_xor_feats {
        all_feats.push(v);
    }

    // Precompute feature means and train-slice counts
    let n_train = split as f64;
    let n_test = m - split;
    let mut feat_train_ones = vec![0.0f64; all_feats.len()];
    for (fi, fv) in all_feats.iter().enumerate() {
        let mut c = 0usize;
        for idx in 0..split {
            if fv.get(idx) {
                c += 1;
            }
        }
        feat_train_ones[fi] = c as f64;
    }

    let mut max_abs_auc = 0.0f64;
    let mut lsb_abs_auc = 0.0f64;
    let mut scores = vec![0.0f64; n_test];
    let mut labels = vec![false; n_test];

    for (bit_idx, kv) in k_vecs.iter().enumerate() {
        let mut k_tr_ones = 0usize;
        for idx in 0..split {
            if kv.get(idx) {
                k_tr_ones += 1;
            }
        }
        let kt = k_tr_ones as f64;
        if kt == 0.0 || kt == n_train {
            continue;
        }
        // Compute train correlation weights
        scores.fill(0.0);
        for (fi, fv) in all_feats.iter().enumerate() {
            let ft = feat_train_ones[fi];
            let denom = (ft * (n_train - ft) * kt * (n_train - kt)).sqrt();
            if denom <= 0.0 {
                continue;
            }
            let mut both = 0usize;
            for idx in 0..split {
                if fv.get(idx) && kv.get(idx) {
                    both += 1;
                }
            }
            let r_tr = (n_train * (both as f64) - ft * kt) / denom;
            // Threshold small weights to avoid pure-noise dilution while keeping real signals sharp
            if r_tr.abs() > 0.04 {
                let fmean = ft / n_train;
                for (ti, s) in scores.iter_mut().enumerate() {
                    let xval = if fv.get(split + ti) { 1.0 } else { 0.0 };
                    *s += r_tr * (xval - fmean);
                }
            }
        }
        for (ti, lbl) in labels.iter_mut().enumerate() {
            *lbl = kv.get(split + ti);
        }
        let auc = compute_auc(&scores, &labels);
        let diff = (auc - 0.5).abs();
        if bit_idx == 0 {
            lsb_abs_auc = diff;
        }
        if diff > max_abs_auc {
            max_abs_auc = diff;
        }
    }

    let max_z_overall = max_z_deg1.max(max_z_deg2_and).max(max_z_deg2_xor);
    AnfAuditMetrics {
        bits,
        num_targets: m,
        total_tests,
        z_crit_curve: z_crit,
        max_z_deg1,
        max_z_deg2_and,
        max_z_deg2_xor,
        max_z_overall,
        bonferroni_hits_curve: bonf_hits,
        mean_mi_bc: sum_mi_bc / (mi_count.max(1) as f64),
        max_mi_bc,
        max_abs_auc_minus_half: max_abs_auc,
        lsb_abs_auc_minus_half: lsb_abs_auc,
    }
}

/// Matched positive-control GF(2) shift-XOR affine map on `b` bits:
/// `x = rotl_b(k, 1) ^ c_x`, `y = k ^ (k >> 1) ^ c_y`.
pub fn eval_shift_xor_control(k: u64, bits: usize, cx: u64, cy: u64) -> (u64, u64) {
    let mask = (1u64 << bits) - 1;
    let km = k & mask;
    let rot1 = ((km << 1) | (km >> (bits - 1))) & mask;
    let x = rot1 ^ (cx & mask);
    let y = km ^ (km >> 1) ^ (cy & mask);
    (x, y)
}

// ============================================================================
// 7. Panel 4: W=16 Negation Pollard Rho (O(1) Working Memory)
// ============================================================================

#[derive(Clone, Copy, Debug)]
struct RhoState {
    pt: Point,
    a: u64,
    b: u64,
}

#[derive(Clone, Debug)]
pub struct RhoSolveResult {
    pub k_recovered: u64,
    pub verified: bool,
    pub steps: u64,
    pub restarts: u64,
    pub peak_bytes: usize,
    pub wall_us: u64,
}

/// Exact W=16 negation-map r-adding Pollard rho with Brent cycle detection and O(1) RAM.
pub fn pollard_rho_negation_w16(
    curve: &Curve,
    target_q: Point,
    rng: &mut SplitMix64,
) -> RhoSolveResult {
    const W: usize = 16;
    let t0 = Instant::now();
    let n = curve.order;
    let mut total_steps = 0u64;
    let mut restarts = 0u64;

    // Peak memory: 16-entry walk table (16 * 40 B) + 2 RhoStates (~80 B) < 800 B
    let peak_bytes = W * std::mem::size_of::<(Point, u64, u64)>() + 2 * std::mem::size_of::<RhoState>();

    loop {
        let mut table = [(Point::INF, 0u64, 0u64); W];
        for entry in &mut table {
            let u = 1 + rng.gen_range(n - 1);
            let v = 1 + rng.gen_range(n - 1);
            let pt = curve.add(curve.scalar_mul(u, curve.gen), curve.scalar_mul(v, target_q));
            *entry = (pt, u, v);
        }

        let pick_idx = |pt: Point| -> usize {
            if pt.inf {
                0
            } else {
                let h = pt.x.wrapping_mul(0x9E37_79B9_7F4A_7C15) >> 60;
                (h as usize) & (W - 1)
            }
        };

        let canon_pt = |mut st: RhoState| -> RhoState {
            if !st.pt.inf && st.pt.y > curve.p - st.pt.y {
                st.pt = curve.neg(st.pt);
                st.a = if st.a == 0 { 0 } else { n - st.a };
                st.b = if st.b == 0 { 0 } else { n - st.b };
            }
            st
        };

        let dbl_state = |st: RhoState| -> RhoState {
            canon_pt(RhoState {
                pt: curve.add(st.pt, st.pt),
                a: mod_add(st.a, st.a, n),
                b: mod_add(st.b, st.b, n),
            })
        };

        let raw_step = |st: RhoState| -> RhoState {
            let st = canon_pt(st);
            let idx = pick_idx(st.pt);
            let (step_pt, du, dv) = table[idx];
            canon_pt(RhoState {
                pt: curve.add(st.pt, step_pt),
                a: mod_add(st.a, du, n),
                b: mod_add(st.b, dv, n),
            })
        };

        // Stateless short-cycle-escaping W=16 negation walk (escapes all fruitless 1/2/4/6-cycles
        // via doubling so restarts drop to ~0 and scaling tracks exact sqrt(pi*N/4)).
        let canon_step = |st: RhoState| -> RhoState {
            let st = canon_pt(st);
            let s1 = raw_step(st);
            if s1.pt == st.pt {
                return dbl_state(st);
            }
            let s2 = raw_step(s1);
            if s2.pt == st.pt {
                return dbl_state(st);
            }
            let s4 = raw_step(raw_step(s2));
            if s4.pt == st.pt {
                return dbl_state(st);
            }
            let s6 = raw_step(raw_step(s4));
            if s6.pt == st.pt {
                return dbl_state(st);
            }
            s1
        };

        let a0 = 1 + rng.gen_range(n - 1);
        let b0 = 1 + rng.gen_range(n - 1);
        let p0 = curve.add(curve.scalar_mul(a0, curve.gen), curve.scalar_mul(b0, target_q));
        let mut init = RhoState { pt: p0, a: a0, b: b0 };
        if !init.pt.inf && init.pt.y > curve.p - init.pt.y {
            init.pt = curve.neg(init.pt);
            init.a = n - init.a;
            init.b = n - init.b;
        }

        // Brent cycle detection
        let mut power = 1u64;
        let mut lam = 1u64;
        let mut tortoise = init;
        let mut hare = canon_step(init);
        total_steps += 1;

        let step_cap = 20 * ((n as f64).sqrt() as u64 + 32);
        let mut local_steps = 1u64;
        let mut collided = false;
        while local_steps < step_cap {
            if tortoise.pt == hare.pt {
                collided = true;
                break;
            }
            if power == lam {
                tortoise = hare;
                power <<= 1;
                lam = 0;
            }
            hare = canon_step(hare);
            lam += 1;
            total_steps += 1;
            local_steps += 1;
        }

        if collided {
            // Check both + and - (since canonical x matches up to sign)
            let db = mod_sub(tortoise.b, hare.b, n);
            if db != 0 {
                let da = mod_sub(hare.a, tortoise.a, n);
                if let Some(inv_db) = mod_inv(db, n) {
                    let k = mod_mul(da, inv_db, n);
                    if k != 0 && curve.scalar_mul(k, curve.gen) == target_q {
                        return RhoSolveResult {
                            k_recovered: k,
                            verified: true,
                            steps: total_steps,
                            restarts,
                            peak_bytes,
                            wall_us: t0.elapsed().as_micros() as u64,
                        };
                    }
                    let k_neg = n - k;
                    if k_neg != 0 && curve.scalar_mul(k_neg, curve.gen) == target_q {
                        return RhoSolveResult {
                            k_recovered: k_neg,
                            verified: true,
                            steps: total_steps,
                            restarts,
                            peak_bytes,
                            wall_us: t0.elapsed().as_micros() as u64,
                        };
                    }
                }
            }
        }
        restarts += 1;
    }
}

// ============================================================================
// 8. Exact OLS Regression with 95% Confidence Interval
// ============================================================================

#[derive(Clone, Debug)]
pub struct OlsFit {
    pub n: usize,
    pub slope: f64,
    pub intercept: f64,
    pub r2: f64,
    pub ci95_lo: f64,
    pub ci95_hi: f64,
}

fn t_crit_975(df: usize) -> f64 {
    match df {
        0 | 1 => 12.706,
        2 => 4.303,
        3 => 3.182,
        4 => 2.776,
        5 => 2.571,
        6 => 2.447,
        7 => 2.365,
        8 => 2.306,
        9 => 2.262,
        10 => 2.228,
        11..=15 => 2.160,
        16..=20 => 2.093,
        21..=30 => 2.052,
        31..=60 => 2.011,
        _ => 1.960,
    }
}

pub fn ols_fit(xs: &[f64], ys: &[f64]) -> OlsFit {
    let n = xs.len();
    assert_eq!(n, ys.len());
    assert!(n >= 2);
    let nf = n as f64;
    let mx = xs.iter().sum::<f64>() / nf;
    let my = ys.iter().sum::<f64>() / nf;
    let mut sxx = 0.0;
    let mut syy = 0.0;
    let mut sxy = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let dx = x - mx;
        let dy = y - my;
        sxx += dx * dx;
        syy += dy * dy;
        sxy += dx * dy;
    }
    let slope = if sxx > 0.0 { sxy / sxx } else { 0.0 };
    let intercept = my - slope * mx;
    let mut sse = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let err = y - (intercept + slope * x);
        sse += err * err;
    }
    let r2 = if syy > 0.0 { (1.0 - sse / syy).clamp(0.0, 1.0) } else { 0.0 };
    let (ci95_lo, ci95_hi) = if n > 2 && sxx > 0.0 {
        let df = n - 2;
        let se = (sse / (df as f64) / sxx).sqrt();
        let half = t_crit_975(df) * se;
        (slope - half, slope + half)
    } else {
        (slope, slope)
    };
    OlsFit {
        n,
        slope,
        intercept,
        r2,
        ci95_lo,
        ci95_hi,
    }
}

// ============================================================================
// 9. Comprehensive Unit Tests (Gate Parity, Soundness, Solver & Rho Integrity)
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_gf2_xorsat_exact_recovery() {
        let mut rng = SplitMix64::new(1234567);
        for &n in &[8usize, 16, 24, 32, 48] {
            for _ in 0..4 {
                let (rows, rhs, x_true) = generate_full_rank_gf2_system(n, &mut rng);
                let (sol, row_ops, bit_ops) = solve_gf2_xorsat(n, &rows, rhs);
                assert_eq!(sol, Some(x_true));
                assert!(verify_gf2_solution(&rows, rhs, x_true));
                assert!(row_ops > 0 && bit_ops > 0);
            }
        }
    }

    #[test]
    fn test_tseitin_fp_mul_exhaustive_p17() {
        let p = 17u64;
        let b = bit_len(p);
        let mut tb = TseitinBuilder::new();
        let u_vars: Vec<u32> = (0..b).map(|_| tb.fresh_var()).collect();
        let v_vars: Vec<u32> = (0..b).map(|_| tb.fresh_var()).collect();
        let u_w: Vec<Wire> = u_vars.iter().map(|&x| Wire::Lit(lit_pos(x))).collect();
        let v_w: Vec<Wire> = v_vars.iter().map(|&x| Wire::Lit(lit_pos(x))).collect();
        let prod_w = tb.fp_mul(&u_w, &v_w, p);
        let out_vars: Vec<u32> = (0..b).map(|_| tb.fresh_var()).collect();
        let out_w: Vec<Wire> = out_vars.iter().map(|&x| Wire::Lit(lit_pos(x))).collect();
        tb.assert_eq_vec(&prod_w, &out_w);
        let cnf = tb.finish(u_vars.clone());

        for u in 0..p {
            for v in 0..p {
                let mut units = Vec::with_capacity(2 * b);
                for i in 0..b {
                    units.push((u_vars[i], ((u >> i) & 1) == 1));
                    units.push((v_vars[i], ((v >> i) & 1) == 1));
                }
                let mut solver = CdclSolver::from_cnf(&cnf, &units);
                let st = solver.solve(DecisionMode::KeyFirst, Some(10));
                assert_eq!(st.conflicts, 0);
                let SolveOutcome::Sat(model) = st.outcome else {
                    panic!("fp_mul circuit must be SAT for u={u}, v={v}");
                };
                let got = extract_key_from_model(&out_vars, &model);
                assert_eq!(got, (u * v) % p);
            }
        }
    }

    #[test]
    fn test_tseitin_ec_scalarmul_exhaustive_4b_and_5b() {
        let mut rng = SplitMix64::new(987654321);
        let mut used = Vec::new();
        for &bits in &[4usize, 5usize] {
            let curve = generate_prime_order_curve(bits, &mut rng, &mut used);
            // Check EVERY scalar k in 1..N-1 has exact unique CNF satisfaction
            for k_true in 1..curve.order {
                let q = curve.scalar_mul(k_true, curve.gen);
                let cnf = build_ec_scalarmul_cnf(&curve, q);
                // 1) Forward check: fixing k_true satisfies CNF with 0 conflicts
                let units: Vec<(u32, bool)> = cnf
                    .key_vars
                    .iter()
                    .enumerate()
                    .map(|(i, &kv)| (kv, ((k_true >> i) & 1) == 1))
                    .collect();
                let mut fwd = CdclSolver::from_cnf(&cnf, &units);
                let st_fwd = fwd.solve(DecisionMode::KeyFirst, Some(1));
                assert_eq!(st_fwd.conflicts, 0);
                assert!(matches!(st_fwd.outcome, SolveOutcome::Sat(_)));

                // 2) Full unconstrained cold solve on selected k values recovers exact k_true
                if k_true <= 5 || k_true == curve.order - 1 {
                    let mut cold = CdclSolver::from_cnf(&cnf, &[]);
                    let st = cold.solve(DecisionMode::KeyFirst, None);
                    assert_eq!(st.root_forced_k_bits, 0);
                    let SolveOutcome::Sat(model) = st.outcome else {
                        panic!("cold solve failed for b={bits}, k={k_true}");
                    };
                    assert!(verify_cnf_model(&cnf, &model));
                    let k_rec = extract_key_from_model(&cnf.key_vars, &model);
                    assert_eq!(k_rec, k_true);
                    assert_eq!(curve.scalar_mul(k_rec, curve.gen), q);
                }
            }
        }
    }

    #[test]
    fn test_shift_xor_control_vs_cold_anf_audit() {
        let mut rng = SplitMix64::new(424242);
        let bits = 12usize;
        let cx = rng.next_u64();
        let cy = rng.next_u64();
        let mut ctrl_samples = Vec::with_capacity(500);
        for _ in 0..500 {
            let k = 1 + rng.gen_range((1u64 << bits) - 1);
            let (x, y) = eval_shift_xor_control(k, bits, cx, cy);
            ctrl_samples.push((k, x, y));
        }
        let res = audit_bit_correlations(bits, &ctrl_samples, 0.01);
        assert!(res.bonferroni_hits_curve > 0);
        assert!(res.max_mi_bc > 0.90);
        assert!(res.max_abs_auc_minus_half > 0.45);
    }

    #[test]
    fn test_pollard_rho_negation_w16_recovery() {
        let mut rng = SplitMix64::new(777777);
        let mut used = Vec::new();
        let curve = generate_prime_order_curve(14, &mut rng, &mut used);
        for _ in 0..4 {
            let k = 1 + rng.gen_range(curve.order - 1);
            let q = curve.scalar_mul(k, curve.gen);
            let res = pollard_rho_negation_w16(&curve, q, &mut rng);
            assert!(res.verified);
            assert_eq!(res.k_recovered, k);
            assert!(res.peak_bytes < 2048);
        }
    }
}
