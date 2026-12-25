#![forbid(unsafe_code)]
//! Wave 8E — Mythos M4 (`M4-CUBIC-PENCIL-NOGO`):
//! Shioda–Tate plane-cubic pencil theorem and exact geometric dictionary
//! for function-field Xedni over prime-order curves `E / F_q`.

use std::env;
use std::fs;
use std::time::Instant;

const ROOT_SEED: u64 = 2026122104;
const PRIMES: [u32; 4] = [31, 61, 127, 251];
const ARITIES: [usize; 3] = [3, 5, 6];
const RANDOM_TUPLES_PER_CELL: usize = 2000;
const PLANTED_PER_PRIME: usize = 200;
const REDUCED_PENCILS_PER_TUPLE: usize = 3;

// Monomial indices for F_q[X, Y, Z]_3:
// 0: X^3, 1: X^2 Y, 2: X Y^2, 3: Y^3, 4: X^2 Z, 5: X Y Z, 6: Y^2 Z, 7: X Z^2, 8: Y Z^2, 9: Z^3
type Cubic = [u32; 10];
// Monomial indices for F_q[X, Y, Z]_2:
// 0: X^2, 1: X Y, 2: Y^2, 3: X Z, 4: Y Z, 5: Z^2
type Conic = [u32; 6];
// Projective line a X + b Y + c Z normalized so first nonzero entry is 1.
type Line = [u32; 3];

#[derive(Clone, Debug)]
struct Rng {
    s: [u64; 4],
}

impl Rng {
    fn from_seed(seed: u64, tag: u64, a: u64, b: u64, c: u64) -> Self {
        let mut sm = seed ^ tag.wrapping_mul(0x9E37_79B9_7F4A_7C15);
        sm ^= a.wrapping_mul(0xBF58_476D_1CE4_E5B9);
        sm ^= b.wrapping_mul(0x94D0_49BB_1331_11EB);
        sm ^= c.wrapping_mul(0xD6E8_FEB8_6659_FD93);
        let mut s = [0u64; 4];
        for slot in &mut s {
            sm = sm.wrapping_add(0x9E37_79B9_7F4A_7C15);
            let mut z = sm;
            z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
            *slot = z ^ (z >> 31);
        }
        if s == [0; 4] {
            s[0] = 1;
        }
        Self { s }
    }

    fn next_u64(&mut self) -> u64 {
        let result = (self.s[1].wrapping_mul(5)).rotate_left(7).wrapping_mul(9);
        let t = self.s[1] << 17;
        self.s[2] ^= self.s[0];
        self.s[3] ^= self.s[1];
        self.s[1] ^= self.s[2];
        self.s[0] ^= self.s[3];
        self.s[2] ^= t;
        self.s[3] = self.s[3].rotate_left(45);
        result
    }

    fn gen_range(&mut self, upper: usize) -> usize {
        assert!(upper > 0);
        let u = upper as u64;
        let zone = u64::MAX - (u64::MAX % u);
        loop {
            let v = self.next_u64();
            if v < zone {
                return (v % u) as usize;
            }
        }
    }
}

#[derive(Clone, Debug)]
struct Fp {
    q: u32,
    inv: Vec<u32>,
    sqrt_tbl: Vec<Option<u32>>,
}

impl Fp {
    fn new(q: u32) -> Self {
        let qu = q as usize;
        let mut inv = vec![0u32; qu];
        for a in 1..q {
            for b in 1..q {
                if (a * b) % q == 1 {
                    inv[a as usize] = b;
                    break;
                }
            }
        }
        let mut sqrt_tbl = vec![None; qu];
        for r in 0..q {
            let sq = ((r * r) % q) as usize;
            if sqrt_tbl[sq].is_none() {
                sqrt_tbl[sq] = Some(r);
            }
        }
        Self { q, inv, sqrt_tbl }
    }

    #[inline]
    fn add(&self, a: u32, b: u32) -> u32 {
        let s = a + b;
        if s >= self.q { s - self.q } else { s }
    }

    #[inline]
    fn sub(&self, a: u32, b: u32) -> u32 {
        if a >= b { a - b } else { a + self.q - b }
    }

    #[inline]
    fn neg(&self, a: u32) -> u32 {
        if a == 0 { 0 } else { self.q - a }
    }

    #[inline]
    fn mul(&self, a: u32, b: u32) -> u32 {
        ((a as u64 * b as u64) % self.q as u64) as u32
    }

    #[inline]
    fn inv(&self, a: u32) -> u32 {
        let r = self.inv[(a % self.q) as usize];
        debug_assert!(!a.is_multiple_of(self.q) && self.mul(a % self.q, r) == 1);
        r
    }

    /// Solve `a2 * x^2 + a1 * x + a0 = 0 (mod q)` when not all coefficients vanish.
    fn solve_deg_le_2(&self, a2: u32, a1: u32, a0: u32) -> Vec<u32> {
        let q = self.q;
        let a2 = a2 % q;
        let a1 = a1 % q;
        let a0 = a0 % q;
        if a2 == 0 {
            if a1 == 0 {
                return Vec::new();
            }
            return vec![self.mul(self.neg(a0), self.inv(a1))];
        }
        // Discriminant a1^2 - 4 a2 a0
        let four_a2 = self.mul(4 % q, a2);
        let disc = self.sub(self.mul(a1, a1), self.mul(four_a2, a0));
        let Some(s) = self.sqrt_tbl[disc as usize] else {
            return Vec::new();
        };
        let inv_2a2 = self.inv(self.mul(2 % q, a2));
        let r1 = self.mul(self.sub(s, a1), inv_2a2);
        if s == 0 {
            vec![r1]
        } else {
            let r2 = self.mul(self.sub(self.neg(s), a1), inv_2a2);
            if r1 <= r2 { vec![r1, r2] } else { vec![r2, r1] }
        }
    }
}

fn is_prime_u32(n: u32) -> bool {
    if n < 2 {
        return false;
    }
    if n.is_multiple_of(2) {
        return n == 2;
    }
    let mut d = 3u32;
    while d * d <= n {
        if n.is_multiple_of(d) {
            return false;
        }
        d += 2;
    }
    true
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
enum Pt {
    Inf,
    Aff(u32, u32),
}

#[derive(Clone, Debug)]
struct Curve {
    fp: Fp,
    a: u32,
    b: u32,
    order: u32,
    non_id_points: Vec<(u32, u32)>,
    f_cubic: Cubic,
}

impl Curve {
    fn try_new(fp: Fp, a: u32, b: u32) -> Option<Self> {
        let q = fp.q;
        let a3 = fp.mul(a, fp.mul(a, a));
        let b2 = fp.mul(b, b);
        let disc_core = fp.add(fp.mul(4 % q, a3), fp.mul(27 % q, b2));
        if disc_core == 0 {
            return None;
        }
        let mut non_id = Vec::new();
        for x in 0..q {
            let rhs = fp.add(fp.add(fp.mul(x, fp.mul(x, x)), fp.mul(a, x)), b);
            if let Some(y) = fp.sqrt_tbl[rhs as usize] {
                non_id.push((x, y));
                if y != 0 {
                    non_id.push((x, q - y));
                }
            }
        }
        let order = (non_id.len() + 1) as u32;
        // F(X,Y,Z) = Y^2 Z - X^3 - A X Z^2 - B Z^3
        let mut f_cubic = [0u32; 10];
        f_cubic[0] = fp.neg(1);
        f_cubic[6] = 1;
        f_cubic[7] = fp.neg(a);
        f_cubic[9] = fp.neg(b);
        Some(Self {
            fp,
            a,
            b,
            order,
            non_id_points: non_id,
            f_cubic,
        })
    }

    fn select_prime_order_pair(q: u32) -> [Self; 2] {
        let fp = Fp::new(q);
        let mut rng = Rng::from_seed(ROOT_SEED, 0xC09E_5E1E, q as u64, 0, 0);
        let total = (q * q) as usize;
        let start = rng.gen_range(total);
        let mut found = Vec::with_capacity(2);
        for step in 0..total {
            let idx = (start + step) % total;
            let a = (idx as u32) / q;
            let b = (idx as u32) % q;
            if let Some(c) = Self::try_new(fp.clone(), a, b) {
                if c.order >= 23 && c.order != q && is_prime_u32(c.order) {
                    found.push(c);
                    if found.len() == 2 {
                        break;
                    }
                }
            }
        }
        assert_eq!(found.len(), 2, "failed to find 2 prime-order curves at q={q}");
        let [c0, c1] = found.try_into().unwrap();
        [c0, c1]
    }

    fn neg_pt(&self, p: Pt) -> Pt {
        match p {
            Pt::Inf => Pt::Inf,
            Pt::Aff(x, y) => Pt::Aff(x, self.fp.neg(y)),
        }
    }

    fn add_pt(&self, p: Pt, r: Pt) -> Pt {
        match (p, r) {
            (Pt::Inf, x) | (x, Pt::Inf) => x,
            (Pt::Aff(x1, y1), Pt::Aff(x2, y2)) => {
                if x1 == x2 {
                    if self.fp.add(y1, y2) == 0 {
                        return Pt::Inf;
                    }
                    // Tangent slope (3 x1^2 + a) / (2 y1)
                    let num = self.fp.add(
                        self.fp.mul(3 % self.fp.q, self.fp.mul(x1, x1)),
                        self.a,
                    );
                    let den = self.fp.mul(2 % self.fp.q, y1);
                    let lam = self.fp.mul(num, self.fp.inv(den));
                    let x3 = self.fp.sub(self.fp.sub(self.fp.mul(lam, lam), x1), x2);
                    let y3 = self.fp.sub(self.fp.mul(lam, self.fp.sub(x1, x3)), y1);
                    Pt::Aff(x3, y3)
                } else {
                    let num = self.fp.sub(y2, y1);
                    let den = self.fp.sub(x2, x1);
                    let lam = self.fp.mul(num, self.fp.inv(den));
                    let x3 = self.fp.sub(self.fp.sub(self.fp.mul(lam, lam), x1), x2);
                    let y3 = self.fp.sub(self.fp.mul(lam, self.fp.sub(x1, x3)), y1);
                    Pt::Aff(x3, y3)
                }
            }
        }
    }

    fn scalar_mul(&self, mut k: i64, p: Pt) -> Pt {
        let mut base = p;
        if k < 0 {
            k = -k;
            base = self.neg_pt(base);
        }
        let mut acc = Pt::Inf;
        let mut m = k as u64;
        while m > 0 {
            if m & 1 == 1 {
                acc = self.add_pt(acc, base);
            }
            base = self.add_pt(base, base);
            m >>= 1;
        }
        acc
    }

    fn sum_points(&self, pts: &[Pt]) -> Pt {
        let mut acc = Pt::Inf;
        for &p in pts {
            acc = self.add_pt(acc, p);
        }
        acc
    }

    fn lin_comb(&self, coeffs: &[i64], pts: &[(u32, u32)]) -> Pt {
        let mut acc = Pt::Inf;
        for (&c, &(x, y)) in coeffs.iter().zip(pts.iter()) {
            if c != 0 {
                acc = self.add_pt(acc, self.scalar_mul(c, Pt::Aff(x, y)));
            }
        }
        acc
    }
}

// ---------- Univariate Polynomials over F_q for Exact Norm / Base-Locus ----------

fn poly_trim(mut p: Vec<u32>) -> Vec<u32> {
    while p.last() == Some(&0) {
        p.pop();
    }
    p
}

fn poly_add(fp: &Fp, a: &[u32], b: &[u32]) -> Vec<u32> {
    let n = a.len().max(b.len());
    let mut out = vec![0u32; n];
    for (i, slot) in out.iter_mut().enumerate() {
        let av = a.get(i).copied().unwrap_or(0);
        let bv = b.get(i).copied().unwrap_or(0);
        *slot = fp.add(av, bv);
    }
    poly_trim(out)
}

fn poly_sub(fp: &Fp, a: &[u32], b: &[u32]) -> Vec<u32> {
    let n = a.len().max(b.len());
    let mut out = vec![0u32; n];
    for (i, slot) in out.iter_mut().enumerate() {
        let av = a.get(i).copied().unwrap_or(0);
        let bv = b.get(i).copied().unwrap_or(0);
        *slot = fp.sub(av, bv);
    }
    poly_trim(out)
}

fn poly_mul(fp: &Fp, a: &[u32], b: &[u32]) -> Vec<u32> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let mut out = vec![0u32; a.len() + b.len() - 1];
    for (i, &av) in a.iter().enumerate() {
        for (j, &bv) in b.iter().enumerate() {
            out[i + j] = fp.add(out[i + j], fp.mul(av, bv));
        }
    }
    poly_trim(out)
}

fn poly_div_rem(fp: &Fp, num: &[u32], den: &[u32]) -> (Vec<u32>, Vec<u32>) {
    let den = poly_trim(den.to_vec());
    assert!(!den.is_empty(), "division by zero polynomial");
    let mut rem = poly_trim(num.to_vec());
    if rem.len() < den.len() {
        return (Vec::new(), rem);
    }
    let ddeg = den.len() - 1;
    let inv_lead = fp.inv(den[ddeg]);
    let mut quot = vec![0u32; rem.len() - ddeg];
    while rem.len() >= den.len() && !rem.is_empty() {
        let rdeg = rem.len() - 1;
        let shift = rdeg - ddeg;
        let coef = fp.mul(rem[rdeg], inv_lead);
        quot[shift] = coef;
        for (i, &dv) in den.iter().enumerate() {
            rem[shift + i] = fp.sub(rem[shift + i], fp.mul(coef, dv));
        }
        rem = poly_trim(rem);
    }
    (poly_trim(quot), rem)
}

fn poly_monic(fp: &Fp, p: Vec<u32>) -> Vec<u32> {
    let p = poly_trim(p);
    if p.is_empty() {
        return p;
    }
    let inv_lc = fp.inv(*p.last().unwrap());
    p.into_iter().map(|c| fp.mul(c, inv_lc)).collect()
}

fn poly_gcd(fp: &Fp, a: &[u32], b: &[u32]) -> Vec<u32> {
    let mut x = poly_trim(a.to_vec());
    let mut y = poly_trim(b.to_vec());
    while !y.is_empty() {
        let (_, r) = poly_div_rem(fp, &x, &y);
        x = y;
        y = r;
    }
    poly_monic(fp, x)
}

fn poly_deriv(fp: &Fp, a: &[u32]) -> Vec<u32> {
    if a.len() <= 1 {
        return Vec::new();
    }
    let mut out = vec![0u32; a.len() - 1];
    for i in 1..a.len() {
        out[i - 1] = fp.mul((i as u32) % fp.q, a[i]);
    }
    poly_trim(out)
}

fn poly_eval(fp: &Fp, p: &[u32], x: u32) -> u32 {
    let mut acc = 0u32;
    for &c in p.iter().rev() {
        acc = fp.add(fp.mul(acc, x), c);
    }
    acc
}

/// Exact check whether `div_E(G)` consists of 9 distinct simple base points over `bar(F_q)`.
fn is_reduced_base_locus(curve: &Curve, g: &Cubic) -> bool {
    let fp = &curve.fp;
    // Vanishing at O=[0:1:0] to exact order 1 requires g[3] == 0 and g[2] != 0.
    if g[3] != 0 || g[2] == 0 {
        return false;
    }
    let f = vec![curve.b, curve.a, 0, 1];
    // P0(x) = (g[2] x + g[6]) f(x) + (g[9] + g[7] x + g[4] x^2 + g[0] x^3)
    let p0_a = poly_mul(fp, &[g[6], g[2]], &f);
    let p0_b = poly_trim(vec![g[9], g[7], g[4], g[0]]);
    let p0 = poly_add(fp, &p0_a, &p0_b);
    let p1 = poly_trim(vec![g[8], g[5], g[1]]);
    let gd = poly_gcd(fp, &p0, &p1);
    if gd.len() > 1 {
        let gd_d = poly_deriv(fp, &gd);
        if poly_gcd(fp, &gd, &gd_d).len() > 1 {
            return false;
        }
        if poly_gcd(fp, &gd, &f).len() > 1 {
            return false;
        }
    }
    let (p0_t, _) = if gd.is_empty() { (p0.clone(), Vec::new()) } else { poly_div_rem(fp, &p0, &gd) };
    let (p1_t, _) = if gd.is_empty() { (p1.clone(), Vec::new()) } else { poly_div_rem(fp, &p1, &gd) };
    let r_tilde = poly_sub(
        fp,
        &poly_mul(fp, &p0_t, &p0_t),
        &poly_mul(fp, &f, &poly_mul(fp, &p1_t, &p1_t)),
    );
    // Total affine base degree must be 8: deg(r_tilde) + 2*deg(gd) == 8
    let deg_gd = gd.len().saturating_sub(1);
    let deg_rt = r_tilde.len().saturating_sub(1);
    if deg_rt + 2 * deg_gd != 8 {
        return false;
    }
    let rt_d = poly_deriv(fp, &r_tilde);
    if poly_gcd(fp, &r_tilde, &rt_d).len() > 1 {
        return false;
    }
    if deg_gd > 0 && poly_gcd(fp, &r_tilde, &gd).len() > 1 {
        return false;
    }
    true
}

// ---------- Cubic Evaluation, Exact F_q RREF Nullspace, & Pencil Construction ----------

fn eval_cubic_row(fp: &Fp, pt: Pt) -> [u32; 10] {
    match pt {
        Pt::Inf => [0, 0, 0, 1, 0, 0, 0, 0, 0, 0],
        Pt::Aff(x, y) => {
            let x2 = fp.mul(x, x);
            let x3 = fp.mul(x2, x);
            let y2 = fp.mul(y, y);
            let y3 = fp.mul(y2, y);
            [
                x3,
                fp.mul(x2, y),
                fp.mul(x, y2),
                y3,
                x2,
                fp.mul(x, y),
                y2,
                x,
                y,
                1,
            ]
        }
    }
}

fn eval_cubic_at(fp: &Fp, h: &Cubic, pt: Pt) -> u32 {
    let row = eval_cubic_row(fp, pt);
    let mut acc = 0u32;
    for (&c, &m) in h.iter().zip(row.iter()) {
        acc = fp.add(acc, fp.mul(c, m));
    }
    acc
}

fn eval_line_at(fp: &Fp, l: &Line, pt: Pt) -> u32 {
    match pt {
        Pt::Inf => l[1],
        Pt::Aff(x, y) => fp.add(fp.add(fp.mul(l[0], x), fp.mul(l[1], y)), l[2]),
    }
}

fn eval_conic_at(fp: &Fp, q: &Conic, pt: Pt) -> u32 {
    match pt {
        Pt::Inf => q[2],
        Pt::Aff(x, y) => {
            let mut acc = 0u32;
            let mons = [
                fp.mul(x, x),
                fp.mul(x, y),
                fp.mul(y, y),
                x,
                y,
                1,
            ];
            for (&c, &m) in q.iter().zip(mons.iter()) {
                acc = fp.add(acc, fp.mul(c, m));
            }
            acc
        }
    }
}

/// Compute exact RREF of an `m x 10` matrix over `F_q`; return `(rank, nullspace_basis)`.
fn rref_nullspace_10(fp: &Fp, mut rows: Vec<[u32; 10]>) -> (usize, Vec<Cubic>) {
    let m = rows.len();
    let mut pivot_cols = Vec::new();
    let mut r = 0usize;
    for col in 0..10 {
        if r >= m {
            break;
        }
        let mut piv = None;
        for (i, row) in rows.iter().enumerate().skip(r) {
            if row[col] != 0 {
                piv = Some(i);
                break;
            }
        }
        let Some(piv_idx) = piv else {
            continue;
        };
        rows.swap(r, piv_idx);
        let inv_p = fp.inv(rows[r][col]);
        for slot in &mut rows[r][col..10] {
            *slot = fp.mul(*slot, inv_p);
        }
        let piv_row = rows[r];
        for (i, row) in rows.iter_mut().enumerate() {
            if i != r && row[col] != 0 {
                let factor = row[col];
                for c in col..10 {
                    row[c] = fp.sub(row[c], fp.mul(factor, piv_row[c]));
                }
            }
        }
        pivot_cols.push(col);
        r += 1;
    }
    let rank = pivot_cols.len();
    let mut is_piv = [false; 10];
    for &c in &pivot_cols {
        is_piv[c] = true;
    }
    let mut basis = Vec::with_capacity(10 - rank);
    for free_col in 0..10 {
        if is_piv[free_col] {
            continue;
        }
        let mut v = [0u32; 10];
        v[free_col] = 1;
        for (row_idx, &pcol) in pivot_cols.iter().enumerate() {
            v[pcol] = fp.neg(rows[row_idx][free_col]);
        }
        basis.push(v);
    }
    (rank, basis)
}

/// Extract a basis `[G_1, ..., G_{8-r}]` of `V(P_1, ..., P_r, O) / <F>`.
fn quotient_pencil_basis(curve: &Curve, pts: &[(u32, u32)]) -> Vec<Cubic> {
    let fp = &curve.fp;
    let r = pts.len();
    let mut eval_rows = Vec::with_capacity(r + 1);
    for &(x, y) in pts {
        eval_rows.push(eval_cubic_row(fp, Pt::Aff(x, y)));
    }
    eval_rows.push(eval_cubic_row(fp, Pt::Inf));
    let (rank, v_basis) = rref_nullspace_10(fp, eval_rows);
    assert_eq!(rank, r + 1, "points on irreducible cubic E must impose r+1 independent conditions");
    assert_eq!(v_basis.len(), 9 - r);
    for &(x, y) in pts {
        debug_assert_eq!(eval_cubic_at(fp, &curve.f_cubic, Pt::Aff(x, y)), 0);
    }
    debug_assert_eq!(eval_cubic_at(fp, &curve.f_cubic, Pt::Inf), 0);

    // Build quotient basis modulo F by tracking linear independence against [F, ...].
    let mut span = vec![curve.f_cubic];
    let mut quot = Vec::with_capacity(8 - r);
    for g in v_basis {
        let mut test = span.clone();
        test.push(g);
        let (rk, _) = rref_nullspace_10(fp, test);
        if rk == span.len() + 1 {
            span.push(g);
            quot.push(g);
        }
    }
    assert_eq!(quot.len(), 8 - r);
    quot
}

fn sample_cubic_from_quotient(fp: &Fp, f_cubic: &Cubic, quot: &[Cubic], rng: &mut Rng) -> Cubic {
    loop {
        let mut coeffs_nonzero = false;
        let mut g = [0u32; 10];
        for b in quot {
            let c = rng.gen_range(fp.q as usize) as u32;
            if c != 0 {
                coeffs_nonzero = true;
                for (slot, &bv) in g.iter_mut().zip(b.iter()) {
                    *slot = fp.add(*slot, fp.mul(c, bv));
                }
            }
        }
        if !coeffs_nonzero {
            continue;
        }
        let cf = rng.gen_range(fp.q as usize) as u32;
        if cf != 0 {
            for (slot, &fv) in g.iter_mut().zip(f_cubic.iter()) {
                *slot = fp.add(*slot, fp.mul(cf, fv));
            }
        }
        return g;
    }
}

// ---------- Exact Projective Cubic Linear-Factor Extractor & Division ----------

fn normalize_line(fp: &Fp, a: u32, b: u32, c: u32) -> Option<Line> {
    let a = a % fp.q;
    let b = b % fp.q;
    let c = c % fp.q;
    if a != 0 {
        let inv = fp.inv(a);
        Some([1, fp.mul(b, inv), fp.mul(c, inv)])
    } else if b != 0 {
        let inv = fp.inv(b);
        Some([0, 1, fp.mul(c, inv)])
    } else if c != 0 {
        Some([0, 0, 1])
    } else {
        None
    }
}

fn mul_line_conic(fp: &Fp, l: &Line, q: &Conic) -> Cubic {
    // l = a X + b Y + c Z
    // q = q0 X^2 + q1 X Y + q2 Y^2 + q3 X Z + q4 Y Z + q5 Z^2
    let [a, b, c] = *l;
    let [q0, q1, q2, q3, q4, q5] = *q;
    let mut h = [0u32; 10];
    // 0: X^3
    h[0] = fp.mul(a, q0);
    // 1: X^2 Y
    h[1] = fp.add(fp.mul(a, q1), fp.mul(b, q0));
    // 2: X Y^2
    h[2] = fp.add(fp.mul(a, q2), fp.mul(b, q1));
    // 3: Y^3
    h[3] = fp.mul(b, q2);
    // 4: X^2 Z
    h[4] = fp.add(fp.mul(a, q3), fp.mul(c, q0));
    // 5: X Y Z
    h[5] = fp.add(fp.add(fp.mul(a, q4), fp.mul(b, q3)), fp.mul(c, q1));
    // 6: Y^2 Z
    h[6] = fp.add(fp.mul(b, q4), fp.mul(c, q2));
    // 7: X Z^2
    h[7] = fp.add(fp.mul(a, q5), fp.mul(c, q3));
    // 8: Y Z^2
    h[8] = fp.add(fp.mul(b, q5), fp.mul(c, q4));
    // 9: Z^3
    h[9] = fp.mul(c, q5);
    h
}

fn mul_line_line(fp: &Fp, l1: &Line, l2: &Line) -> Conic {
    let [a1, b1, c1] = *l1;
    let [a2, b2, c2] = *l2;
    [
        fp.mul(a1, a2),
        fp.add(fp.mul(a1, b2), fp.mul(b1, a2)),
        fp.mul(b1, b2),
        fp.add(fp.mul(a1, c2), fp.mul(c1, a2)),
        fp.add(fp.mul(b1, c2), fp.mul(c1, b2)),
        fp.mul(c1, c2),
    ]
}

/// Exact division `Q = H / L` in `F_q[X, Y, Z]`, returning `Some(Q)` iff `L | H`.
fn exact_div_cubic_by_line(fp: &Fp, h: &Cubic, l: &Line) -> Option<Conic> {
    let [a, b, c] = *l;
    let q = if a != 0 {
        let ia = fp.inv(a);
        let q0 = fp.mul(h[0], ia);
        let q1 = fp.mul(fp.sub(h[1], fp.mul(b, q0)), ia);
        let q2 = fp.mul(fp.sub(h[2], fp.mul(b, q1)), ia);
        let q3 = fp.mul(fp.sub(h[4], fp.mul(c, q0)), ia);
        let q4 = fp.mul(
            fp.sub(fp.sub(h[5], fp.mul(b, q3)), fp.mul(c, q1)),
            ia,
        );
        let q5 = fp.mul(fp.sub(h[7], fp.mul(c, q3)), ia);
        [q0, q1, q2, q3, q4, q5]
    } else if b != 0 {
        let ib = fp.inv(b);
        let q0 = fp.mul(h[1], ib);
        let q1 = fp.mul(h[2], ib);
        let q2 = fp.mul(h[3], ib);
        let q3 = fp.mul(fp.sub(h[5], fp.mul(c, q1)), ib);
        let q4 = fp.mul(fp.sub(h[6], fp.mul(c, q2)), ib);
        let q5 = fp.mul(fp.sub(h[8], fp.mul(c, q4)), ib);
        [q0, q1, q2, q3, q4, q5]
    } else {
        // L = [0, 0, 1] = Z
        [h[4], h[5], h[6], h[7], h[8], h[9]]
    };
    if &mul_line_conic(fp, l, &q) == h {
        Some(q)
    } else {
        None
    }
}

/// Exact division `L2 = Q / L1` in `F_q[X, Y, Z]`, returning `Some(L2)` iff `L1 | Q`.
fn exact_div_conic_by_line(fp: &Fp, q: &Conic, l1: &Line) -> Option<Line> {
    let [a, b, c] = *l1;
    let raw = if a != 0 {
        let ia = fp.inv(a);
        let a2 = fp.mul(q[0], ia);
        let b2 = fp.mul(fp.sub(q[1], fp.mul(b, a2)), ia);
        let c2 = fp.mul(fp.sub(q[3], fp.mul(c, a2)), ia);
        [a2, b2, c2]
    } else if b != 0 {
        let ib = fp.inv(b);
        let a2 = fp.mul(q[1], ib);
        let b2 = fp.mul(q[2], ib);
        let c2 = fp.mul(fp.sub(q[4], fp.mul(c, b2)), ib);
        [a2, b2, c2]
    } else {
        [q[3], q[4], q[5]]
    };
    if &mul_line_line(fp, l1, &raw) == q {
        normalize_line(fp, raw[0], raw[1], raw[2])
    } else {
        None
    }
}

/// Fast exact extractor of all normalized projective linear factors `L | H` over `F_q`.
/// Runs in `O(1)` operations on every `H` with `H(O) = 0` and `Z !| H`.
fn find_linear_factors_fast(fp: &Fp, h: &Cubic) -> Vec<Line> {
    if h == &[0; 10] {
        return Vec::new();
    }
    let q = fp.q;
    let mut found = Vec::new();

    // 1. Check L = Z = [0, 0, 1]
    let z_line = [0, 0, 1];
    let z_divides = h[0] == 0 && h[1] == 0 && h[2] == 0 && h[3] == 0;
    if z_divides {
        found.push(z_line);
    }

    // 2. Check b == 0 lines: L = [1, 0, c] = X + c Z (requires H(0,1,0) = h[3] == 0)
    if h[3] == 0 {
        // H(-c Z, Y, Z) = Y^2 Z (h[6] - c h[2]) + Y Z^2 (h[1] c^2 - h[5] c + h[8]) + Z^3 (...)
        let c_candidates: Vec<u32> = if h[2] != 0 {
            vec![fp.mul(h[6], fp.inv(h[2]))]
        } else if h[6] != 0 {
            Vec::new()
        } else if h[1] != 0 || h[5] != 0 || h[8] != 0 {
            fp.solve_deg_le_2(h[1], fp.neg(h[5]), h[8])
        } else {
            (0..q).collect()
        };
        for c in c_candidates {
            let l = [1, 0, c];
            if exact_div_cubic_by_line(fp, h, &l).is_some() {
                found.push(l);
            }
        }
    }

    // 3. Check b != 0 lines: raw (a, 1, c) -> normalized later.
    // Necessary condition on Z = 0: H(1, -a, 0) = h[0] - a h[1] + a^2 h[2] - a^3 h[3] == 0.
    let a_candidates: Vec<u32> = if !z_divides && h[3] == 0 {
        // Quadratic/linear in `a`: h[2] a^2 - h[1] a + h[0] == 0 (O(1)!)
        fp.solve_deg_le_2(h[2], fp.neg(h[1]), h[0])
    } else {
        (0..q)
            .filter(|&a| {
                let a2 = fp.mul(a, a);
                let a3 = fp.mul(a2, a);
                let val = fp.sub(
                    fp.add(h[0], fp.mul(h[2], a2)),
                    fp.add(fp.mul(h[1], a), fp.mul(h[3], a3)),
                );
                val == 0
            })
            .collect()
    };

    for a in a_candidates {
        let a2 = fp.mul(a, a);
        // Substitute Y = -a X - c Z into H(X, Y, Z):
        // Coeff of X^2 Z is c * (-h[1] + 2 a h[2] - 3 a^2 h[3]) + (h[4] - a h[5] + a^2 h[6]) == 0.
        let lin_c = fp.sub(
            fp.mul(2 % q, fp.mul(a, h[2])),
            fp.add(h[1], fp.mul(3 % q, fp.mul(a2, h[3]))),
        );
        let const_c = fp.add(fp.sub(h[4], fp.mul(a, h[5])), fp.mul(a2, h[6]));

        let c_candidates: Vec<u32> = if lin_c != 0 {
            vec![fp.mul(fp.neg(const_c), fp.inv(lin_c))]
        } else if const_c != 0 {
            Vec::new()
        } else {
            // Coeff of X Z^2 in H(X, -a X - c Z, Z):
            // c^2 (h[2] - 3 a h[3]) + c (-h[5] + 2 a h[6]) + (h[7] - a h[8]) == 0
            let q2 = fp.sub(h[2], fp.mul(3 % q, fp.mul(a, h[3])));
            let q1 = fp.sub(fp.mul(2 % q, fp.mul(a, h[6])), h[5]);
            let q0 = fp.sub(h[7], fp.mul(a, h[8]));
            if q2 != 0 || q1 != 0 {
                fp.solve_deg_le_2(q2, q1, q0)
            } else if q0 != 0 {
                Vec::new()
            } else {
                (0..q).collect()
            }
        };

        for c in c_candidates {
            if let Some(nl) = normalize_line(fp, a, 1, c) {
                if exact_div_cubic_by_line(fp, h, &nl).is_some() {
                    found.push(nl);
                }
            }
        }
    }

    found.sort_unstable();
    found.dedup();
    found
}

/// Determinant of the `3 x 3` symmetric matrix `2 * M_Q` (vanishes iff `Q` splits over `bar(F_q)`).
fn conic_2m_det(fp: &Fp, q: &Conic) -> u32 {
    // 2 M_Q = [[2 q0, q1, q3], [q1, 2 q2, q4], [q3, q4, 2 q5]]
    let m00 = fp.mul(2 % fp.q, q[0]);
    let m01 = q[1];
    let m02 = q[3];
    let m11 = fp.mul(2 % fp.q, q[2]);
    let m12 = q[4];
    let m22 = fp.mul(2 % fp.q, q[5]);

    let c00 = fp.sub(fp.mul(m11, m22), fp.mul(m12, m12));
    let c01 = fp.sub(fp.mul(m01, m22), fp.mul(m12, m02));
    let c02 = fp.sub(fp.mul(m01, m12), fp.mul(m11, m02));
    fp.add(
        fp.sub(fp.mul(m00, c00), fp.mul(m01, c01)),
        fp.mul(m02, c02),
    )
}

// ---------- Exact Local Intersection Multiplicity & Component Kernel ----------

#[derive(Clone, Debug, PartialEq, Eq)]
enum Component {
    Line(Line),
    IrredConic(Conic),
    ConjLinePair(Conic),
}

fn factor_reducible_cubic(fp: &Fp, h: &Cubic) -> Option<Vec<Component>> {
    let lines = find_linear_factors_fast(fp, h);
    if lines.is_empty() {
        return None;
    }
    let l1 = lines[0];
    let q_rem = exact_div_cubic_by_line(fp, h, &l1).expect("verified linear factor must divide H");

    // Check if any discovered F_q-linear factor divides q_rem.
    for &cand in &lines {
        if let Some(l3) = exact_div_conic_by_line(fp, &q_rem, &cand) {
            let mut triple = [l1, cand, l3];
            triple.sort_unstable();
            let mut comps = Vec::new();
            for l in triple {
                if comps.last() != Some(&Component::Line(l)) {
                    comps.push(Component::Line(l));
                }
            }
            return Some(comps);
        }
    }

    if conic_2m_det(fp, &q_rem) == 0 {
        Some(vec![Component::Line(l1), Component::ConjLinePair(q_rem)])
    } else {
        Some(vec![Component::Line(l1), Component::IrredConic(q_rem)])
    }
}

/// Exact intersection multiplicity `m_P(C, E)` (`0..=6`) via local power series on `E / F_q`.
fn intersection_mult_line(curve: &Curve, l: &Line, pt: Pt) -> usize {
    let fp = &curve.fp;
    if eval_line_at(fp, l, pt) != 0 {
        return 0;
    }
    match pt {
        Pt::Inf => {
            // Near O=[0:1:0], (X, Y, Z) = (t, 1, t^3 + O(t^7)): l(t, 1, t^3) = l[1] + l[0] t + l[2] t^3
            if l[1] != 0 {
                0
            } else if l[0] != 0 {
                1
            } else {
                3
            }
        }
        Pt::Aff(x0, y0) => {
            let y_ser = local_y_series(curve, x0, y0);
            // l[0] (x0 + t) + l[1] y(t) + l[2]
            for (k, &yk) in y_ser.iter().enumerate().take(4) {
                let mut coef = if k == 0 {
                    fp.add(fp.mul(l[0], x0), l[2])
                } else if k == 1 {
                    l[0]
                } else {
                    0
                };
                coef = fp.add(coef, fp.mul(l[1], yk));
                if coef != 0 {
                    return k;
                }
            }
            3
        }
    }
}

fn intersection_mult_conic(curve: &Curve, q: &Conic, pt: Pt) -> usize {
    let fp = &curve.fp;
    if eval_conic_at(fp, q, pt) != 0 {
        return 0;
    }
    match pt {
        Pt::Inf => {
            // Q(t, 1, t^3) = q2 + q1 t + q0 t^2 + q4 t^3 + q3 t^4 + q5 t^6 (exact mod t^7!)
            let coeffs = [q[2], q[1], q[0], q[4], q[3], 0, q[5]];
            for (k, &c) in coeffs.iter().enumerate() {
                if c != 0 {
                    return k;
                }
            }
            6
        }
        Pt::Aff(x0, y0) => {
            let y_ser = local_y_series(curve, x0, y0);
            let mut x_ser = [0u32; 7];
            x_ser[0] = x0;
            x_ser[1] = 1;
            let xx = series_mul_7(fp, &x_ser, &x_ser);
            let xy = series_mul_7(fp, &x_ser, &y_ser);
            let yy = series_mul_7(fp, &y_ser, &y_ser);
            for k in 0..7 {
                let mut c = 0u32;
                c = fp.add(c, fp.mul(q[0], xx[k]));
                c = fp.add(c, fp.mul(q[1], xy[k]));
                c = fp.add(c, fp.mul(q[2], yy[k]));
                c = fp.add(c, fp.mul(q[3], x_ser[k]));
                c = fp.add(c, fp.mul(q[4], y_ser[k]));
                if k == 0 {
                    c = fp.add(c, q[5]);
                }
                if c != 0 {
                    return k;
                }
            }
            6
        }
    }
}

/// Local expansion `y(t)` at `(x0, y0)` with `x(t) = x0 + t`, exact modulo `t^7` (`y0 != 0` since `N` is odd prime).
fn local_y_series(curve: &Curve, x0: u32, y0: u32) -> [u32; 7] {
    assert_ne!(y0, 0, "odd prime-order curve has no 2-torsion points");
    let fp = &curve.fp;
    // f(x0 + t) = (x0^3 + a x0 + b) + (3 x0^2 + a) t + 3 x0 t^2 + t^3
    let mut f_ser = [0u32; 7];
    let x0_2 = fp.mul(x0, x0);
    f_ser[0] = fp.add(fp.add(fp.mul(x0_2, x0), fp.mul(curve.a, x0)), curve.b);
    f_ser[1] = fp.add(fp.mul(3 % fp.q, x0_2), curve.a);
    f_ser[2] = fp.mul(3 % fp.q, x0);
    f_ser[3] = 1;

    let mut y = [0u32; 7];
    y[0] = y0;
    let inv_2y0 = fp.inv(fp.mul(2 % fp.q, y0));
    for k in 1..7 {
        let mut conv = 0u32;
        for i in 1..k {
            conv = fp.add(conv, fp.mul(y[i], y[k - i]));
        }
        y[k] = fp.mul(fp.sub(f_ser[k], conv), inv_2y0);
    }
    y
}

fn series_mul_7(fp: &Fp, a: &[u32; 7], b: &[u32; 7]) -> [u32; 7] {
    let mut out = [0u32; 7];
    for k in 0..7 {
        let mut s = 0u32;
        for i in 0..=k {
            s = fp.add(s, fp.mul(a[i], b[k - i]));
        }
        out[k] = s;
    }
    out
}

/// Exact integer nullspace of `w^T B = 0` for `k <= 3` rows.
/// Returns basis vectors `w in Z^k` with `w^T B == 0`.
fn left_integer_kernel(b_rows: &[Vec<i64>]) -> Vec<Vec<i64>> {
    let k = b_rows.len();
    if k == 0 {
        return Vec::new();
    }
    let ncols = b_rows[0].len();
    if ncols == 0 {
        let mut id = Vec::with_capacity(k);
        for i in 0..k {
            let mut e = vec![0i64; k];
            e[i] = 1;
            id.push(e);
        }
        return id;
    }
    // Transpose B (ncols x k) and solve B^T w = 0 over Q using exact i128 RREF.
    let mut mat = vec![vec![0i128; k]; ncols];
    for (r_idx, row) in b_rows.iter().enumerate() {
        for (c_idx, &val) in row.iter().enumerate() {
            mat[c_idx][r_idx] = val as i128;
        }
    }
    let mut piv_cols = Vec::new();
    let mut r = 0usize;
    for col in 0..k {
        if r >= ncols {
            break;
        }
        let Some(piv) = (r..ncols).find(|&i| mat[i][col] != 0) else {
            continue;
        };
        mat.swap(r, piv);
        for i in 0..ncols {
            if i != r && mat[i][col] != 0 {
                let pval = mat[r][col];
                let ival = mat[i][col];
                let g = gcd_i128(pval.abs(), ival.abs());
                let mp = pval / g;
                let mi = ival / g;
                let piv_snap = mat[r].clone();
                for (slot, &pr) in mat[i].iter_mut().zip(piv_snap.iter()).take(k) {
                    *slot = *slot * mp - pr * mi;
                }
                normalize_row_i128(&mut mat[i]);
            }
        }
        normalize_row_i128(&mut mat[r]);
        piv_cols.push(col);
        r += 1;
    }
    let mut is_piv = vec![false; k];
    for &c in &piv_cols {
        is_piv[c] = true;
    }
    let mut basis = Vec::new();
    for free_col in 0..k {
        if is_piv[free_col] {
            continue;
        }
        let mut lcm_piv = 1i128;
        for (ri, &pcol) in piv_cols.iter().enumerate() {
            let p = mat[ri][pcol].abs();
            lcm_piv = (lcm_piv / gcd_i128(lcm_piv, p)) * p;
        }
        let mut w = vec![0i128; k];
        w[free_col] = lcm_piv;
        for (ri, &pcol) in piv_cols.iter().enumerate() {
            w[pcol] = -(mat[ri][free_col] * (lcm_piv / mat[ri][pcol]));
        }
        normalize_row_i128(&mut w);
        let wi64: Vec<i64> = w.into_iter().map(|v| v as i64).collect();
        for c_idx in 0..ncols {
            let dot: i128 = wi64
                .iter()
                .zip(b_rows.iter())
                .map(|(&wv, brow)| (wv as i128) * (brow[c_idx] as i128))
                .sum();
            assert_eq!(dot, 0, "exact integer kernel verification failed");
        }
        basis.push(wi64);
    }
    basis
}

fn gcd_i128(mut a: i128, mut b: i128) -> i128 {
    a = a.abs();
    b = b.abs();
    while b != 0 {
        let r = a % b;
        a = b;
        b = r;
    }
    if a == 0 { 1 } else { a }
}

fn normalize_row_i128(row: &mut [i128]) {
    let mut g = 0i128;
    for &v in row.iter() {
        if v != 0 {
            g = if g == 0 { v.abs() } else { gcd_i128(g, v.abs()) };
        }
    }
    if g > 1 {
        for slot in row.iter_mut() {
            *slot /= g;
        }
    }
    if let Some(&first_nz) = row.iter().find(|&&v| v != 0) {
        if first_nz < 0 {
            for slot in row.iter_mut() {
                *slot = -*slot;
            }
        }
    }
}

fn normalize_rel_i64(rel: &mut [i64]) {
    let mut tmp: Vec<i128> = rel.iter().map(|&v| v as i128).collect();
    normalize_row_i128(&mut tmp);
    for (dst, src) in rel.iter_mut().zip(tmp) {
        *dst = src as i64;
    }
}

/// Extract all nontrivial prescribed-section relations `n in Z^r \ {0}` induced
/// by the component-incidence matrix of a reducible fiber `H`.
fn fiber_component_relations(curve: &Curve, pts: &[(u32, u32)], h: &Cubic) -> Vec<Vec<i64>> {
    let Some(comps) = factor_reducible_cubic(&curve.fp, h) else {
        return Vec::new();
    };
    let r = pts.len();

    // Enumerate all F_q-rational affine points on E \ S_0 where H vanishes.
    let mut unpresc_rat = Vec::new();
    for &(x, y) in &curve.non_id_points {
        if !pts.contains(&(x, y)) && eval_cubic_at(&curve.fp, h, Pt::Aff(x, y)) == 0 {
            unpresc_rat.push((x, y));
        }
    }

    // Build rows across irreducible bar(F_q)-components:
    // Note: if a ConjLinePair(q_c) occurs, it splits over F_{q^2} into two conjugate lines L2, bar(L2)
    // meeting at a single F_q-point P_sing (if on E, each line has mult 1 at P_sing and 2 distinct
    // non-F_q points of its own!).
    let mut a_rows: Vec<Vec<i64>> = Vec::new();
    let mut b_rows_rat: Vec<Vec<i64>> = Vec::new();
    let mut non_rat_rem_degs: Vec<usize> = Vec::new();
    let mut comp_tags: Vec<Component> = Vec::new();

    for comp in comps {
        match &comp {
            Component::Line(l) => {
                let mut a_row = vec![0i64; r];
                let mut sum_rat = intersection_mult_line(curve, l, Pt::Inf);
                for (i, &(x, y)) in pts.iter().enumerate() {
                    let m = intersection_mult_line(curve, l, Pt::Aff(x, y));
                    a_row[i] = m as i64;
                    sum_rat += m;
                }
                let mut b_row = vec![0i64; unpresc_rat.len()];
                for (u, &(ux, uy)) in unpresc_rat.iter().enumerate() {
                    let m = intersection_mult_line(curve, l, Pt::Aff(ux, uy));
                    b_row[u] = m as i64;
                    sum_rat += m;
                }
                assert!(sum_rat <= 3);
                a_rows.push(a_row);
                b_rows_rat.push(b_row);
                non_rat_rem_degs.push(3 - sum_rat);
                comp_tags.push(comp);
            }
            Component::IrredConic(qc) => {
                let mut a_row = vec![0i64; r];
                let mut sum_rat = intersection_mult_conic(curve, qc, Pt::Inf);
                for (i, &(x, y)) in pts.iter().enumerate() {
                    let m = intersection_mult_conic(curve, qc, Pt::Aff(x, y));
                    a_row[i] = m as i64;
                    sum_rat += m;
                }
                let mut b_row = vec![0i64; unpresc_rat.len()];
                for (u, &(ux, uy)) in unpresc_rat.iter().enumerate() {
                    let m = intersection_mult_conic(curve, qc, Pt::Aff(ux, uy));
                    b_row[u] = m as i64;
                    sum_rat += m;
                }
                assert!(sum_rat <= 6);
                a_rows.push(a_row);
                b_rows_rat.push(b_row);
                non_rat_rem_degs.push(6 - sum_rat);
                comp_tags.push(comp);
            }
            Component::ConjLinePair(qc) => {
                // Two Galois-conjugate lines L2, bar(L2) over F_{q^2} \ F_q.
                // Each line has >= 2 distinct conjugate base points in E(F_{q^2}) \ E(F_q)
                // disjoint from the other conjugate line (unless singular point has mult >= 4, impossible).
                // Represent L2 and bar(L2) as two rows sharing rational mult/2 at the singular F_q point
                // and each carrying its own private non-rational unprescribed column!
                let mut a_half = vec![0i64; r];
                let mut sum_rat_half = intersection_mult_conic(curve, qc, Pt::Inf) / 2;
                for (i, &(x, y)) in pts.iter().enumerate() {
                    let m = intersection_mult_conic(curve, qc, Pt::Aff(x, y)) / 2;
                    a_half[i] = m as i64;
                    sum_rat_half += m;
                }
                let mut b_half = vec![0i64; unpresc_rat.len()];
                for (u, &(ux, uy)) in unpresc_rat.iter().enumerate() {
                    let m = intersection_mult_conic(curve, qc, Pt::Aff(ux, uy)) / 2;
                    b_half[u] = m as i64;
                    sum_rat_half += m;
                }
                let rem = 3usize.saturating_sub(sum_rat_half);
                for _ in 0..2 {
                    a_rows.push(a_half.clone());
                    b_rows_rat.push(b_half.clone());
                    non_rat_rem_degs.push(rem);
                    comp_tags.push(Component::ConjLinePair(*qc));
                }
            }
        }
    }

    // Handle non-F_q unprescribed base points:
    // Could an F_q-line L (with 2 non-F_q points, i.e., 1 F_q point + a quadratic conjugate pair)
    // share that exact quadratic conjugate pair with an IrredConic Q?
    // That occurs iff L cap Q = {U, bar(U)} lies completely on E, i.e., substituting L into Q and F
    // gives the same quadratic polynomial in F_q[x]! Let's check that exact condition!
    let nrows = a_rows.len();
    let mut shared_pair: Option<(usize, usize)> = None;
    if nrows == 2 && non_rat_rem_degs[0] >= 2 && non_rat_rem_degs[1] >= 2 {
        if let (Component::Line(l), Component::IrredConic(qc)) = (&comp_tags[0], &comp_tags[1]) {
            if line_and_conic_share_nonrat_pair_on_e(curve, l, qc) {
                shared_pair = Some((0, 1));
            }
        }
    }

    let mut b_full = b_rows_rat;
    if let Some((i0, i1)) = shared_pair {
        for (ri, row) in b_full.iter_mut().enumerate() {
            row.push(if ri == i0 || ri == i1 { 1 } else { 0 });
        }
        let rem0 = non_rat_rem_degs[i0] - 2;
        let rem1 = non_rat_rem_degs[i1] - 2;
        if rem0 > 0 {
            for (ri, row) in b_full.iter_mut().enumerate() {
                row.push(if ri == i0 { rem0 as i64 } else { 0 });
            }
        }
        if rem1 > 0 {
            for (ri, row) in b_full.iter_mut().enumerate() {
                row.push(if ri == i1 { rem1 as i64 } else { 0 });
            }
        }
    } else {
        for (ri, &rem) in non_rat_rem_degs.iter().enumerate() {
            if rem > 0 {
                for (rj, row) in b_full.iter_mut().enumerate() {
                    row.push(if rj == ri { rem as i64 } else { 0 });
                }
            }
        }
    }

    let w_basis = left_integer_kernel(&b_full);
    let mut rels = Vec::new();
    for w in w_basis {
        let mut rel = vec![0i64; r];
        for (ri, &wv) in w.iter().enumerate() {
            if wv != 0 {
                for c in 0..r {
                    rel[c] += wv * a_rows[ri][c];
                }
            }
        }
        if rel.iter().any(|&v| v != 0) {
            normalize_rel_i64(&mut rel);
            if !rels.contains(&rel) {
                rels.push(rel);
            }
        }
    }
    rels
}

/// Exact check whether an `F_q`-line `L` and irreducible conic `Q` intersect in a
/// conjugate `F_{q^2} \ F_q` point pair lying on `E`.
fn line_and_conic_share_nonrat_pair_on_e(curve: &Curve, l: &Line, qc: &Conic) -> bool {
    let fp = &curve.fp;
    let [a, b, c] = *l;
    if b != 0 {
        // y = m x + d where m = -a/b, d = -c/b
        let ib = fp.inv(b);
        let m = fp.mul(fp.neg(a), ib);
        let d = fp.mul(fp.neg(c), ib);
        // E(x, m x + d) = (m x + d)^2 - (x^3 + A x + B)
        let lin_y = [d, m];
        let y2 = poly_mul(fp, &lin_y, &lin_y);
        let f = vec![curve.b, curve.a, 0, 1];
        let e_poly = poly_sub(fp, &f, &y2);
        // Q(x, m x + d, 1)
        let q_poly = poly_add(
            fp,
            &poly_add(
                fp,
                &poly_mul(fp, &[qc[0]], &[0, 0, 1]),
                &poly_mul(fp, &[qc[1]], &poly_mul(fp, &[0, 1], &lin_y)),
            ),
            &poly_add(
                fp,
                &poly_mul(fp, &[qc[2]], &y2),
                &poly_add(
                    fp,
                    &[qc[5], qc[3]],
                    &poly_mul(fp, &[qc[4]], &lin_y),
                ),
            ),
        );
        let g = poly_gcd(fp, &e_poly, &q_poly);
        // Must have a degree-2 irreducible factor (no F_q roots)
        if g.len() == 3 {
            (0..fp.q).all(|x| poly_eval(fp, &g, x) != 0)
        } else {
            false
        }
    } else {
        // Vertical line X + c Z = 0 -> x0 = -c/a is F_q-rational; y^2 = f(x0).
        let x0 = fp.mul(fp.neg(c), fp.inv(a));
        let rhs = fp.add(
            fp.add(fp.mul(x0, fp.mul(x0, x0)), fp.mul(curve.a, x0)),
            curve.b,
        );
        if fp.sqrt_tbl[rhs as usize].is_some() {
            return false;
        }
        // Check if Q(x0, y, 1) = qc[2] y^2 + (qc[1] x0 + qc[4]) y + (qc[0] x0^2 + qc[3] x0 + qc[5])
        // vanishes for y^2 = rhs, i.e., y-coeff == 0 and const + qc[2]*rhs == 0.
        let y_coef = fp.add(fp.mul(qc[1], x0), qc[4]);
        let c_coef = fp.add(
            fp.add(fp.mul(qc[0], fp.mul(x0, x0)), fp.mul(qc[3], x0)),
            fp.add(qc[5], fp.mul(qc[2], rhs)),
        );
        y_coef == 0 && c_coef == 0
    }
}

/// Scan all `q` non-`F` projective fibers `H in {F + t_0 G : t_0 in F_q^*} U {G}` of `<F, G>`.
fn scan_pencil_relations(curve: &Curve, pts: &[(u32, u32)], g: &Cubic) -> Vec<Vec<i64>> {
    let fp = &curve.fp;
    let mut all_rels = Vec::new();
    // 1. Fiber at t_0 = infinity: H = G
    for rel in fiber_component_relations(curve, pts, g) {
        if !all_rels.contains(&rel) {
            all_rels.push(rel);
        }
    }
    // 2. Fibers F + t_0 G for t_0 in 1..q (note t_0 = 0 is smooth irreducible F)
    for t0 in 1..fp.q {
        let mut h = [0u32; 10];
        for i in 0..10 {
            h[i] = fp.add(curve.f_cubic[i], fp.mul(t0, g[i]));
        }
        for rel in fiber_component_relations(curve, pts, &h) {
            if !all_rels.contains(&rel) {
                all_rels.push(rel);
            }
        }
    }
    all_rels
}

// ---------- Pre-existing Geometry & Short-Relation Classification on E(F_q) ----------

#[derive(Clone, Copy, Debug, Default)]
struct PreexistingFlags {
    has_line_3: bool,       // 3-subset of {P_1..P_r} sums to O
    has_conic_6_no_o: bool, // 6-subset of {P_1..P_r} sums to O
    has_conic_5_with_o: bool, // 5-subset of {P_1..P_r} + O sums to O
    has_b1_any: bool,       // any nonzero n in [-1, 1]^r with sum n_i P_i = O
    has_b2_any: bool,       // any nonzero n in [-2, 2]^r with sum n_i P_i = O
}

impl PreexistingFlags {
    fn has_s0_collinear_or_coconic(self) -> bool {
        self.has_line_3 || self.has_conic_6_no_o || self.has_conic_5_with_o
    }

    fn has_pure_no_o_line_or_conic(self) -> bool {
        self.has_line_3 || self.has_conic_6_no_o
    }
}

fn classify_preexisting(curve: &Curve, pts: &[(u32, u32)]) -> PreexistingFlags {
    let r = pts.len();
    let p_aff: Vec<Pt> = pts.iter().map(|&(x, y)| Pt::Aff(x, y)).collect();
    let mut flags = PreexistingFlags::default();

    // 3-subsets
    for i in 0..r {
        for j in (i + 1)..r {
            for k in (j + 1)..r {
                if curve.sum_points(&[p_aff[i], p_aff[j], p_aff[k]]) == Pt::Inf {
                    flags.has_line_3 = true;
                }
            }
        }
    }
    // 5-subsets (+ O)
    if r >= 5 {
        for i0 in 0..r {
            for i1 in (i0 + 1)..r {
                for i2 in (i1 + 1)..r {
                    for i3 in (i2 + 1)..r {
                        for i4 in (i3 + 1)..r {
                            if curve.sum_points(&[
                                p_aff[i0], p_aff[i1], p_aff[i2], p_aff[i3], p_aff[i4],
                            ]) == Pt::Inf
                            {
                                flags.has_conic_5_with_o = true;
                            }
                        }
                    }
                }
            }
        }
    }
    // 6-subsets
    if r >= 6 {
        for i0 in 0..r {
            for i1 in (i0 + 1)..r {
                for i2 in (i1 + 1)..r {
                    for i3 in (i2 + 1)..r {
                        for i4 in (i3 + 1)..r {
                            for i5 in (i4 + 1)..r {
                                if curve.sum_points(&[
                                    p_aff[i0], p_aff[i1], p_aff[i2], p_aff[i3], p_aff[i4],
                                    p_aff[i5],
                                ]) == Pt::Inf
                                {
                                    flags.has_conic_6_no_o = true;
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    flags.has_b1_any = flags.has_s0_collinear_or_coconic() || has_box_relation(curve, pts, 1);
    flags.has_b2_any = flags.has_b1_any || has_box_relation(curve, pts, 2);
    flags
}

fn has_box_relation(curve: &Curve, pts: &[(u32, u32)], bound: i64) -> bool {
    let r = pts.len();
    // Meet-in-the-middle split r = left + right so 5^3 = 125 steps max!
    let mid = r / 2;
    let mut left_pts = Vec::new();
    enum_box_sums(curve, &pts[..mid], bound, 0, Pt::Inf, false, &mut left_pts);
    let mut right_pts = Vec::new();
    enum_box_sums(curve, &pts[mid..], bound, 0, Pt::Inf, false, &mut right_pts);

    for &(lp, l_nz) in &left_pts {
        if l_nz && lp == Pt::Inf {
            return true;
        }
    }
    for &(rp, r_nz) in &right_pts {
        if r_nz && rp == Pt::Inf {
            return true;
        }
    }
    let mut right_neg_nz: Vec<Pt> = right_pts
        .iter()
        .filter(|&&(_, nz)| nz)
        .map(|&(p, _)| curve.neg_pt(p))
        .collect();
    right_neg_nz.sort_unstable();
    for &(lp, l_nz) in &left_pts {
        if l_nz && right_neg_nz.binary_search(&lp).is_ok() {
            return true;
        }
    }
    false
}

fn enum_box_sums(
    curve: &Curve,
    pts: &[(u32, u32)],
    bound: i64,
    idx: usize,
    acc: Pt,
    any_nz: bool,
    out: &mut Vec<(Pt, bool)>,
) {
    if idx == pts.len() {
        out.push((acc, any_nz));
        return;
    }
    let p = Pt::Aff(pts[idx].0, pts[idx].1);
    for c in -bound..=bound {
        let next = if c == 0 {
            acc
        } else {
            curve.add_pt(acc, curve.scalar_mul(c, p))
        };
        enum_box_sums(curve, pts, bound, idx + 1, next, any_nz || c != 0, out);
    }
}

// ---------- Tuple Generators (Random Non-Degenerate & Planted Controls) ----------

fn sample_nondeg_tuple(curve: &Curve, r: usize, rng: &mut Rng) -> Vec<(u32, u32)> {
    let mut out: Vec<(u32, u32)> = Vec::with_capacity(r);
    while out.len() < r {
        let cand = curve.non_id_points[rng.gen_range(curve.non_id_points.len())];
        if out.iter().all(|&(x, _)| x != cand.0) {
            out.push(cand);
        }
    }
    out
}

fn sample_planted_collinear_r3(curve: &Curve, rng: &mut Rng) -> Vec<(u32, u32)> {
    loop {
        let p1 = curve.non_id_points[rng.gen_range(curve.non_id_points.len())];
        let p2 = curve.non_id_points[rng.gen_range(curve.non_id_points.len())];
        if p1.0 == p2.0 {
            continue;
        }
        let s = curve.add_pt(Pt::Aff(p1.0, p1.1), Pt::Aff(p2.0, p2.1));
        let Pt::Aff(x3, y3) = curve.neg_pt(s) else {
            continue;
        };
        if x3 != p1.0 && x3 != p2.0 {
            return vec![p1, p2, (x3, y3)];
        }
    }
}

fn sample_planted_pure_coconic_r6(curve: &Curve, rng: &mut Rng) -> Vec<(u32, u32)> {
    loop {
        let mut pts = sample_nondeg_tuple(curve, 5, rng);
        let p_aff: Vec<Pt> = pts.iter().map(|&(x, y)| Pt::Aff(x, y)).collect();
        let sum5 = curve.sum_points(&p_aff);
        let Pt::Aff(x6, y6) = curve.neg_pt(sum5) else {
            continue;
        };
        if pts.iter().any(|&(x, _)| x == x6) {
            continue;
        }
        pts.push((x6, y6));
        let flags = classify_preexisting(curve, &pts);
        if flags.has_conic_6_no_o && !flags.has_line_3 && !flags.has_conic_5_with_o {
            return pts;
        }
    }
}

fn sample_reduced_pencil(curve: &Curve, quot: &[Cubic], rng: &mut Rng) -> Cubic {
    for _ in 0..256 {
        let g = sample_cubic_from_quotient(&curve.fp, &curve.f_cubic, quot, rng);
        if is_reduced_base_locus(curve, &g) {
            return g;
        }
    }
    panic!("failed to sample reduced 9-base-point pencil at q={}", curve.fp.q);
}

// ---------- Experiment Cell Execution ----------

#[derive(Clone, Debug)]
struct CellSummary {
    q: u32,
    curve_set: usize,
    a: u32,
    b: u32,
    order_n: u32,
    r: usize,
    tuples: usize,
    hits_reduced_any: usize,
    hits_pure_no_o_rel: usize,
    hits_line_3: usize,
    hits_conic_6_no_o: usize,
    hits_conic_5_with_o: usize,
    non_collinear_non_coconic_hits: usize,
    dictionary_false_negatives: usize,
    pencil_disagreements: usize,
    unfiltered_hits: usize,
    unfiltered_no_b2_violations: usize,
    specialization_violations: usize,
    b1_preexisting_tuples: usize,
}

fn run_random_cell(
    curve: &Curve,
    curve_set: usize,
    r: usize,
    num_tuples: usize,
    batch_seed: u64,
) -> CellSummary {
    let mut summary = CellSummary {
        q: curve.fp.q,
        curve_set,
        a: curve.a,
        b: curve.b,
        order_n: curve.order,
        r,
        tuples: num_tuples,
        hits_reduced_any: 0,
        hits_pure_no_o_rel: 0,
        hits_line_3: 0,
        hits_conic_6_no_o: 0,
        hits_conic_5_with_o: 0,
        non_collinear_non_coconic_hits: 0,
        dictionary_false_negatives: 0,
        pencil_disagreements: 0,
        unfiltered_hits: 0,
        unfiltered_no_b2_violations: 0,
        specialization_violations: 0,
        b1_preexisting_tuples: 0,
    };

    for tidx in 0..num_tuples {
        let mut rng = Rng::from_seed(
            ROOT_SEED,
            0x414E_D000 + (curve_set as u64) * 17 + batch_seed * 1009,
            curve.fp.q as u64,
            r as u64,
            tidx as u64,
        );
        let pts = sample_nondeg_tuple(curve, r, &mut rng);
        let flags = classify_preexisting(curve, &pts);
        if flags.has_b1_any {
            summary.b1_preexisting_tuples += 1;
        }
        if flags.has_line_3 {
            summary.hits_line_3 += 1;
        }
        if flags.has_conic_6_no_o {
            summary.hits_conic_6_no_o += 1;
        }
        if flags.has_conic_5_with_o {
            summary.hits_conic_5_with_o += 1;
        }

        let quot = quotient_pencil_basis(curve, &pts);
        let mut pencil_hit_flags = [false; REDUCED_PENCILS_PER_TUPLE];
        let mut any_pure_no_o = false;

        for slot in &mut pencil_hit_flags {
            let g = sample_reduced_pencil(curve, &quot, &mut rng);
            let rels = scan_pencil_relations(curve, &pts, &g);
            for rel in &rels {
                if curve.lin_comb(rel, &pts) != Pt::Inf {
                    summary.specialization_violations += 1;
                }
                let wt = rel.iter().filter(|&&c| c != 0).count();
                let all_unit_pos = rel.iter().all(|&c| c == 0 || c == 1);
                if all_unit_pos && (wt == 3 || wt == 6) {
                    any_pure_no_o = true;
                }
            }
            *slot = !rels.is_empty();
        }

        if pencil_hit_flags.windows(2).any(|w| w[0] != w[1]) {
            summary.pencil_disagreements += 1;
        }
        let hit = pencil_hit_flags.iter().any(|&b| b);
        if hit {
            summary.hits_reduced_any += 1;
            if !flags.has_s0_collinear_or_coconic() {
                summary.non_collinear_non_coconic_hits += 1;
            }
        } else if flags.has_s0_collinear_or_coconic() {
            summary.dictionary_false_negatives += 1;
        }
        assert_eq!(
            any_pure_no_o,
            flags.has_pure_no_o_line_or_conic(),
            "pure no-O line/conic bijection mismatch"
        );
        if any_pure_no_o {
            summary.hits_pure_no_o_rel += 1;
        }

        // Secondary unfiltered random pencil diagnostic
        let g_raw = sample_cubic_from_quotient(&curve.fp, &curve.f_cubic, &quot, &mut rng);
        let raw_rels = scan_pencil_relations(curve, &pts, &g_raw);
        if !raw_rels.is_empty() {
            summary.unfiltered_hits += 1;
            for rel in &raw_rels {
                if curve.lin_comb(rel, &pts) != Pt::Inf {
                    summary.specialization_violations += 1;
                }
            }
            if !flags.has_b2_any {
                summary.unfiltered_no_b2_violations += 1;
            }
        }
    }

    summary
}

#[derive(Clone, Debug)]
struct PlantedSummary {
    q: u32,
    order_n: u32,
    kind: &'static str,
    r: usize,
    tuples: usize,
    recovered_exact: usize,
    false_negatives: usize,
    specialization_violations: usize,
}

fn run_planted_control(
    curve: &Curve,
    r: usize,
    num_tuples: usize,
    batch_seed: u64,
) -> PlantedSummary {
    let kind = if r == 3 { "planted_collinear_r3" } else { "planted_coconic_r6" };
    let expected_rel = vec![1i64; r];
    let mut recovered_exact = 0usize;
    let mut false_negatives = 0usize;
    let mut specialization_violations = 0usize;

    for tidx in 0..num_tuples {
        let mut rng = Rng::from_seed(
            ROOT_SEED,
            0x91A4_7ED0 + batch_seed * 1013,
            curve.fp.q as u64,
            r as u64,
            tidx as u64,
        );
        let pts = if r == 3 {
            sample_planted_collinear_r3(curve, &mut rng)
        } else {
            sample_planted_pure_coconic_r6(curve, &mut rng)
        };
        let quot = quotient_pencil_basis(curve, &pts);
        let g = sample_reduced_pencil(curve, &quot, &mut rng);
        let rels = scan_pencil_relations(curve, &pts, &g);
        for rel in &rels {
            if curve.lin_comb(rel, &pts) != Pt::Inf {
                specialization_violations += 1;
            }
        }
        if rels.contains(&expected_rel) {
            recovered_exact += 1;
        } else {
            false_negatives += 1;
        }
    }

    PlantedSummary {
        q: curve.fp.q,
        order_n: curve.order,
        kind,
        r,
        tuples: num_tuples,
        recovered_exact,
        false_negatives,
        specialization_violations,
    }
}

fn ols_neg_log_rate_vs_log_n(points: &[(f64, f64)]) -> f64 {
    let n = points.len() as f64;
    let mx = points.iter().map(|p| p.0.ln()).sum::<f64>() / n;
    let my = points.iter().map(|p| -p.1.ln()).sum::<f64>() / n;
    let mut num = 0.0;
    let mut den = 0.0;
    for &(ord_n, rate) in points {
        let dx = ord_n.ln() - mx;
        let dy = (-rate.ln()) - my;
        num += dx * dy;
        den += dx * dx;
    }
    num / den
}

fn binom(n: usize, k: usize) -> usize {
    if k > n {
        return 0;
    }
    let mut num = 1usize;
    let mut den = 1usize;
    for i in 0..k {
        num *= n - i;
        den *= i + 1;
    }
    num / den
}

// ---------- Otto Single-Arm Mode ----------

fn run_otto_arm() {
    let arm = env::var("OTTO_ARM").expect("OTTO_ARM required in --otto mode");
    let seed: u64 = env::var("OTTO_SEED")
        .expect("OTTO_SEED required in --otto mode")
        .parse()
        .expect("OTTO_SEED must be integer");
    let metrics_path = env::var("OTTO_METRICS").expect("OTTO_METRICS required in --otto mode");

    let tuples_per_prime = 250usize;
    let mut reducible_hits_r3 = 0usize;
    let mut reducible_hits_r6 = 0usize;
    let mut false_positives = 0usize;
    let mut false_negatives = 0usize;
    let mut spec_violations = 0usize;

    for q in PRIMES {
        let [c0, _] = Curve::select_prime_order_pair(q);
        match arm.as_str() {
            "planted_baseline" | "planted_aa" => {
                let p3 = run_planted_control(&c0, 3, tuples_per_prime, seed);
                let p6 = run_planted_control(&c0, 6, tuples_per_prime, seed);
                reducible_hits_r3 += p3.recovered_exact;
                reducible_hits_r6 += p6.recovered_exact;
                false_negatives += p3.false_negatives + p6.false_negatives;
                spec_violations += p3.specialization_violations + p6.specialization_violations;
            }
            "random_generic" => {
                let s3 = run_random_cell(&c0, 0, 3, tuples_per_prime, seed);
                let s5 = run_random_cell(&c0, 0, 5, tuples_per_prime, seed);
                let s6 = run_random_cell(&c0, 0, 6, tuples_per_prime, seed);
                reducible_hits_r3 += s3.hits_reduced_any;
                reducible_hits_r6 += s6.hits_reduced_any;
                false_positives += s3.non_collinear_non_coconic_hits
                    + s5.non_collinear_non_coconic_hits
                    + s6.non_collinear_non_coconic_hits;
                false_negatives += s3.dictionary_false_negatives
                    + s5.dictionary_false_negatives
                    + s6.dictionary_false_negatives;
                spec_violations += s3.specialization_violations
                    + s5.specialization_violations
                    + s6.specialization_violations;
            }
            other => panic!("unknown OTTO_ARM: {other}"),
        }
    }

    let json = format!(
        "{{\"reducible_hits_r3\":{},\"reducible_hits_r6\":{},\"non_generic_false_positives\":{},\"dictionary_false_negatives\":{},\"specialization_violations\":{}}}\n",
        reducible_hits_r3, reducible_hits_r6, false_positives, false_negatives, spec_violations
    );
    fs::write(metrics_path, json).expect("failed writing OTTO_METRICS");
}

// ---------- Full Measurement Suite & JSON Output ----------

fn run_full_suite(out_path: &str) {
    let t0 = Instant::now();
    let mut planted_rows = Vec::new();
    let mut primary_cells = Vec::new();
    let mut aa_cells = Vec::new();

    for q in PRIMES {
        let [c0, c1] = Curve::select_prime_order_pair(q);
        planted_rows.push(run_planted_control(&c0, 3, PLANTED_PER_PRIME, 0));
        planted_rows.push(run_planted_control(&c0, 6, PLANTED_PER_PRIME, 0));
        for r in ARITIES {
            primary_cells.push(run_random_cell(&c0, 0, r, RANDOM_TUPLES_PER_CELL, 0));
        }
        aa_cells.push(run_random_cell(&c1, 1, 3, RANDOM_TUPLES_PER_CELL, 0));
    }

    let wall_s = t0.elapsed().as_secs_f64();

    // Aggregate P1, P2, P3, and falsifier checks
    let planted_total: usize = planted_rows.iter().map(|p| p.tuples).sum();
    let planted_recovered: usize = planted_rows.iter().map(|p| p.recovered_exact).sum();
    let planted_fn: usize = planted_rows.iter().map(|p| p.false_negatives).sum();

    let total_random_tuples: usize = primary_cells.iter().map(|c| c.tuples).sum();
    let total_non_generic_fp: usize = primary_cells
        .iter()
        .map(|c| c.non_collinear_non_coconic_hits)
        .sum();
    let total_dict_fn: usize = primary_cells
        .iter()
        .map(|c| c.dictionary_false_negatives)
        .sum();
    let total_pencil_disagree: usize = primary_cells.iter().map(|c| c.pencil_disagreements).sum();
    let total_spec_violations: usize = primary_cells
        .iter()
        .chain(aa_cells.iter())
        .map(|c| c.specialization_violations)
        .sum::<usize>()
        + planted_rows
            .iter()
            .map(|p| p.specialization_violations)
            .sum::<usize>();
    let total_unfiltered_no_b2: usize = primary_cells
        .iter()
        .chain(aa_cells.iter())
        .map(|c| c.unfiltered_no_b2_violations)
        .sum();
    let aa_non_generic_fp: usize = aa_cells
        .iter()
        .map(|c| c.non_collinear_non_coconic_hits)
        .sum();

    let r3_pts_set0: Vec<(f64, f64)> = primary_cells
        .iter()
        .filter(|c| c.r == 3)
        .map(|c| (c.order_n as f64, (c.hits_reduced_any as f64) / (c.tuples as f64)))
        .collect();
    let r3_pts_set1: Vec<(f64, f64)> = aa_cells
        .iter()
        .map(|c| (c.order_n as f64, (c.hits_reduced_any as f64) / (c.tuples as f64)))
        .collect();

    let r3_slope_set0 = ols_neg_log_rate_vs_log_n(&r3_pts_set0);
    let r3_slope_set1 = ols_neg_log_rate_vs_log_n(&r3_pts_set1);
    let r3_aa_slope_gap = (r3_slope_set0 - r3_slope_set1).abs();

    let mut max_ratio_to_3r_over_n = 0.0f64;
    let mut primes_exceeding_10x_bound = 0usize;
    for q in PRIMES {
        let mut any_exceed_at_q = false;
        for c in primary_cells.iter().filter(|c| c.q == q) {
            let rate = (c.hits_reduced_any as f64) / (c.tuples as f64);
            let box_b1_bound = (3usize.pow(c.r as u32) as f64) / (c.order_n as f64);
            let ratio = rate / box_b1_bound;
            if ratio > max_ratio_to_3r_over_n {
                max_ratio_to_3r_over_n = ratio;
            }
            if rate > 10.0 * box_b1_bound {
                any_exceed_at_q = true;
            }
        }
        if any_exceed_at_q {
            primes_exceeding_10x_bound += 1;
        }
    }

    let falsifier_fired = total_non_generic_fp > 0
        || total_unfiltered_no_b2 > 0
        || total_spec_violations > 0
        || primes_exceeding_10x_bound >= 2;

    let mut js = String::with_capacity(16384);
    js.push_str("{\n");
    js.push_str("  \"study_id\": \"M4-CUBIC-PENCIL-NOGO-20261221\",\n");
    js.push_str(&format!("  \"root_seed\": {ROOT_SEED},\n"));
    js.push_str(&format!("  \"wall_seconds\": {wall_s:.6},\n"));
    js.push_str(&format!("  \"falsifier_fired\": {falsifier_fired},\n"));
    js.push_str(&format!("  \"planted_total\": {planted_total},\n"));
    js.push_str(&format!("  \"planted_recovered_exact\": {planted_recovered},\n"));
    js.push_str(&format!("  \"planted_false_negatives\": {planted_fn},\n"));
    js.push_str(&format!("  \"random_primary_tuples_total\": {total_random_tuples},\n"));
    js.push_str(&format!("  \"non_collinear_non_coconic_hits\": {total_non_generic_fp},\n"));
    js.push_str(&format!("  \"dictionary_false_negatives\": {total_dict_fn},\n"));
    js.push_str(&format!("  \"pencil_disagreements_across_3_samples\": {total_pencil_disagree},\n"));
    js.push_str(&format!("  \"unfiltered_no_b2_violations\": {total_unfiltered_no_b2},\n"));
    js.push_str(&format!("  \"specialization_violations\": {total_spec_violations},\n"));
    js.push_str(&format!("  \"aa_non_collinear_non_coconic_hits\": {aa_non_generic_fp},\n"));
    js.push_str(&format!("  \"r3_neg_log_rate_slope_set0\": {r3_slope_set0:.6},\n"));
    js.push_str(&format!("  \"r3_neg_log_rate_slope_set1\": {r3_slope_set1:.6},\n"));
    js.push_str(&format!("  \"r3_aa_slope_gap\": {r3_aa_slope_gap:.6},\n"));
    js.push_str(&format!("  \"max_hit_rate_over_3powr_div_n\": {max_ratio_to_3r_over_n:.6},\n"));
    js.push_str("  \"planted_controls\": [\n");
    for (idx, p) in planted_rows.iter().enumerate() {
        let comma = if idx + 1 == planted_rows.len() { "" } else { "," };
        js.push_str(&format!(
            "    {{\"q\": {}, \"order_n\": {}, \"kind\": \"{}\", \"r\": {}, \"tuples\": {}, \"recovered_exact\": {}, \"false_negatives\": {}, \"specialization_violations\": {}}}{comma}\n",
            p.q, p.order_n, p.kind, p.r, p.tuples, p.recovered_exact, p.false_negatives, p.specialization_violations
        ));
    }
    js.push_str("  ],\n  \"primary_cells\": [\n");
    for (idx, c) in primary_cells.iter().enumerate() {
        let comma = if idx + 1 == primary_cells.len() { "" } else { "," };
        let rate_all = (c.hits_reduced_any as f64) / (c.tuples as f64);
        let rate_pure = (c.hits_pure_no_o_rel as f64) / (c.tuples as f64);
        let theory_pure = ((binom(c.r, 3) + binom(c.r, 6)) as f64) / (c.order_n as f64);
        let theory_s0 = ((binom(c.r, 3) + binom(c.r + 1, 6)) as f64) / (c.order_n as f64);
        let bound_b1 = (3usize.pow(c.r as u32) as f64) / (c.order_n as f64);
        js.push_str(&format!(
            "    {{\"q\": {}, \"curve_set\": {}, \"a\": {}, \"b\": {}, \"order_n\": {}, \"r\": {}, \"tuples\": {}, \"hits_reduced_any\": {}, \"hits_pure_no_o_rel\": {}, \"hits_line_3\": {}, \"hits_conic_6_no_o\": {}, \"hits_conic_5_with_o\": {}, \"non_collinear_non_coconic_hits\": {}, \"dictionary_false_negatives\": {}, \"pencil_disagreements\": {}, \"unfiltered_hits\": {}, \"unfiltered_no_b2_violations\": {}, \"b1_preexisting_tuples\": {}, \"empirical_rate_s0\": {rate_all:.6}, \"empirical_rate_pure_no_o\": {rate_pure:.6}, \"theory_c3_plus_c6_div_n\": {theory_pure:.6}, \"theory_s0_div_n\": {theory_s0:.6}, \"box_b1_3powr_div_n\": {bound_b1:.6}}}{comma}\n",
            c.q, c.curve_set, c.a, c.b, c.order_n, c.r, c.tuples,
            c.hits_reduced_any, c.hits_pure_no_o_rel, c.hits_line_3, c.hits_conic_6_no_o, c.hits_conic_5_with_o,
            c.non_collinear_non_coconic_hits, c.dictionary_false_negatives, c.pencil_disagreements,
            c.unfiltered_hits, c.unfiltered_no_b2_violations, c.b1_preexisting_tuples
        ));
    }
    js.push_str("  ],\n  \"aa_control_cells\": [\n");
    for (idx, c) in aa_cells.iter().enumerate() {
        let comma = if idx + 1 == aa_cells.len() { "" } else { "," };
        let rate_all = (c.hits_reduced_any as f64) / (c.tuples as f64);
        let theory = 1.0 / (c.order_n as f64);
        js.push_str(&format!(
            "    {{\"q\": {}, \"curve_set\": {}, \"a\": {}, \"b\": {}, \"order_n\": {}, \"r\": {}, \"tuples\": {}, \"hits_reduced_any\": {}, \"non_collinear_non_coconic_hits\": {}, \"dictionary_false_negatives\": {}, \"empirical_rate\": {rate_all:.6}, \"theory_1_div_n\": {theory:.6}}}{comma}\n",
            c.q, c.curve_set, c.a, c.b, c.order_n, c.r, c.tuples,
            c.hits_reduced_any, c.non_collinear_non_coconic_hits, c.dictionary_false_negatives
        ));
    }
    js.push_str("  ]\n}\n");

    fs::write(out_path, &js).expect("failed writing results JSON");
    println!(
        "M4-CUBIC-PENCIL-NOGO complete in {wall_s:.3}s: planted={planted_recovered}/{planted_total}, non_generic_fp={total_non_generic_fp}, dict_fn={total_dict_fn}, spec_viol={total_spec_violations}, r3_slope_set0={r3_slope_set0:.4}, r3_slope_set1={r3_slope_set1:.4}, falsifier={falsifier_fired}"
    );
}

fn main() {
    let args: Vec<String> = env::args().collect();
    if args.iter().any(|a| a == "--otto") {
        run_otto_arm();
        return;
    }
    let mut out_path = String::from("results-summary.json");
    let mut i = 1;
    while i < args.len() {
        if args[i] == "--out" && i + 1 < args.len() {
            out_path = args[i + 1].clone();
            i += 2;
        } else {
            panic!("unknown CLI flag: {}", args[i]);
        }
    }
    run_full_suite(&out_path);
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Brute-force enumeration of all `q^2 + q + 1` projective lines `[a : b : c] in P^2(F_q)`
    /// dividing `H`, used to cross-check `find_linear_factors_fast`.
    fn find_linear_factors_bruteforce(fp: &Fp, h: &Cubic) -> Vec<Line> {
        let q = fp.q;
        let mut lines = Vec::new();
        for b in 0..q {
            for c in 0..q {
                let l = [1, b, c];
                if exact_div_cubic_by_line(fp, h, &l).is_some() {
                    lines.push(l);
                }
            }
        }
        for c in 0..q {
            let l = [0, 1, c];
            if exact_div_cubic_by_line(fp, h, &l).is_some() {
                lines.push(l);
            }
        }
        let z = [0, 0, 1];
        if exact_div_cubic_by_line(fp, h, &z).is_some() {
            lines.push(z);
        }
        lines.sort_unstable();
        lines
    }

    #[test]
    fn fast_linear_factor_finder_matches_bruteforce_exhaustively_across_regimes() {
        for &q in &[31u32, 61u32] {
            let fp = Fp::new(q);
            let mut rng = Rng::from_seed(ROOT_SEED, 0x7E57_0001, q as u64, 0, 0);
            // 1. 250 random cubics (both unrestricted and H(O)=0)
            for t in 0..250usize {
                let mut h = [0u32; 10];
                for slot in &mut h {
                    *slot = rng.gen_range(q as usize) as u32;
                }
                if t.is_multiple_of(2) {
                    h[3] = 0;
                }
                if h == [0; 10] {
                    h[0] = 1;
                }
                assert_eq!(
                    find_linear_factors_fast(&fp, &h),
                    find_linear_factors_bruteforce(&fp, &h),
                    "mismatch on random cubic at q={q}, t={t}"
                );
            }
            // 2. 200 planted L * Q cubics (including Z * Q and vertical lines)
            for t in 0..200usize {
                let l = if t.is_multiple_of(10) {
                    [0, 0, 1]
                } else if t.is_multiple_of(5) {
                    [0, 1, rng.gen_range(q as usize) as u32]
                } else {
                    [1, rng.gen_range(q as usize) as u32, rng.gen_range(q as usize) as u32]
                };
                let mut qc = [0u32; 6];
                while qc == [0; 6] {
                    for slot in &mut qc {
                        *slot = rng.gen_range(q as usize) as u32;
                    }
                }
                let h = mul_line_conic(&fp, &l, &qc);
                let fast = find_linear_factors_fast(&fp, &h);
                let brute = find_linear_factors_bruteforce(&fp, &h);
                assert!(fast.contains(&l));
                assert_eq!(fast, brute, "mismatch on L*Q cubic at q={q}, t={t}");
            }
            // 3. 150 planted 3-line L1 * L2 * L3 cubics (including repeated lines)
            for t in 0..150usize {
                let l1 = [1, rng.gen_range(q as usize) as u32, rng.gen_range(q as usize) as u32];
                let l2 = if t.is_multiple_of(3) {
                    l1
                } else {
                    [1, rng.gen_range(q as usize) as u32, rng.gen_range(q as usize) as u32]
                };
                let l3 = if t.is_multiple_of(7) {
                    [0, 0, 1]
                } else {
                    [1, rng.gen_range(q as usize) as u32, rng.gen_range(q as usize) as u32]
                };
                let q12 = mul_line_line(&fp, &l1, &l2);
                let h = mul_line_conic(&fp, &l3, &q12);
                assert_eq!(
                    find_linear_factors_fast(&fp, &h),
                    find_linear_factors_bruteforce(&fp, &h),
                    "mismatch on 3-line cubic at q={q}, t={t}"
                );
            }
        }
    }

    #[test]
    fn prime_order_curves_and_group_law_are_exact() {
        for q in PRIMES {
            let pair = Curve::select_prime_order_pair(q);
            assert!(pair[0].a != pair[1].a || pair[0].b != pair[1].b);
            for c in &pair {
                assert!(is_prime_u32(c.order));
                assert_ne!(c.order, q);
                for &(x, y) in c.non_id_points.iter().take(25) {
                    assert_eq!(c.scalar_mul(c.order as i64, Pt::Aff(x, y)), Pt::Inf);
                }
            }
        }
    }

    #[test]
    fn cayley_bacharach_dictionary_exact_on_planted_and_random_samples() {
        for &q in &[31u32, 61u32] {
            let [c0, _] = Curve::select_prime_order_pair(q);
            let p3 = run_planted_control(&c0, 3, 40, 7);
            assert_eq!(p3.recovered_exact, 40);
            assert_eq!(p3.false_negatives, 0);
            assert_eq!(p3.specialization_violations, 0);

            let p6 = run_planted_control(&c0, 6, 40, 7);
            assert_eq!(p6.recovered_exact, 40);
            assert_eq!(p6.false_negatives, 0);
            assert_eq!(p6.specialization_violations, 0);

            for &r in &[3usize, 5, 6] {
                let cell = run_random_cell(&c0, 0, r, 120, 7);
                assert_eq!(cell.non_collinear_non_coconic_hits, 0);
                assert_eq!(cell.dictionary_false_negatives, 0);
                assert_eq!(cell.pencil_disagreements, 0);
                assert_eq!(cell.specialization_violations, 0);
                assert_eq!(cell.unfiltered_no_b2_violations, 0);
            }
        }
    }
}
