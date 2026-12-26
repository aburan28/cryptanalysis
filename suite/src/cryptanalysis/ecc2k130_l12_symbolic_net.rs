//! Symbolic (generic) rank-2 elliptic-net evaluator for the ECC2K-130
//! height-barrier investigation.
//!
//! The Lean certificate decomposition (`ECSolve.QuotientHalve.common`) says
//! the recovered denominator is `D = D0^(8*H^2)`, where `D0` is the common
//! denominator of the `13*3^(r-1)` *short* net values (one axis in
//! `[-6,6]`, the rest in `[-1,1]`).  The degree bound for `D0` is
//! `2*cap(4r+6)*13*3^(r-1)` (~2^224 bits), independent of the radius `H`.
//! That bound is a worst case; the *actual* degree of `D0` is the open
//! question this module probes.
//!
//! The concrete F2m net evaluator (`Ecc2k130Net2::w`) returns characteristic-2
//! field elements, so it carries no denominator information.  The net values
//! are nevertheless genuine rational functions of the curve coordinates:
//! the confluent determinant base case gives `W = det*z_factor/denom` with
//! `denom = prod (x_i+x_j)^(m_i*m_j)`, and the parity recurrence divides by
//! `Z(P)`.  This module evaluates the same recurrence over a multivariate
//! polynomial ring `F2[x1,y1,z1,x2,y2,z2]` with the values carried as
//! numerator/denominator polynomial pairs, so the common denominator `D0` of a
//! set of net values can be computed exactly and its true degree compared to
//! the Lean worst-case bound.
//!
//! Scope: this is the generic rational evaluator used only for the height
//! investigation (small generic instances).  It is *not* the production
//! recovery path, which stays on the exact F2m evaluator.

use std::collections::BTreeMap;

use crate::binary_ecc::f2m::{F2mElement, IrreduciblePoly};

/// A monomial is an exponent vector, one entry per ring variable.
type Mono = Vec<u32>;

/// One multivariate polynomial over F2: a sparse map from monomials to
/// coefficients (always reduced to 0 or 1; zero coefficients are absent).
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Poly2 {
    /// `nvars` is the number of ring variables (fixed for the whole type
    /// within one evaluation); monomials are exponent vectors of length
    /// `nvars`.
    nvars: usize,
    terms: BTreeMap<Mono, u8>,
}

impl Poly2 {
    pub fn zero(nvars: usize) -> Self {
        Self { nvars, terms: BTreeMap::new() }
    }

    pub fn one(nvars: usize) -> Self {
        let mut t = BTreeMap::new();
        t.insert(vec![0u32; nvars], 1);
        Self { nvars, terms: t }
    }

    /// The variable at index `i` (exponent 1 in slot `i`).
    pub fn var(nvars: usize, i: usize) -> Self {
        assert!(i < nvars, "variable index out of range");
        let mut m = vec![0u32; nvars];
        m[i] = 1;
        let mut t = BTreeMap::new();
        t.insert(m, 1);
        Self { nvars, terms: t }
    }

    pub fn nvars(&self) -> usize {
        self.nvars
    }

    pub fn n_terms(&self) -> usize {
        self.terms.len()
    }

    pub fn is_zero(&self) -> bool {
        self.terms.is_empty()
    }

    pub fn is_one(&self) -> bool {
        self.terms.len() == 1
            && self.terms.values().next() == Some(&1)
            && self.terms.keys().next().map(|m| m.iter().all(|&e| e == 0)) == Some(true)
    }

    /// Total degree (max over monomials of the sum of exponents).
    pub fn total_degree(&self) -> u32 {
        self.terms
            .keys()
            .map(|m| m.iter().map(|&e| e).sum())
            .max()
            .unwrap_or(0)
    }

    fn add_term(&mut self, m: Mono, c: u8) {
        if c == 0 {
            return;
        }
        match self.terms.get_mut(&m) {
            Some(existing) => {
                let s = *existing ^ c;
                if s == 0 {
                    self.terms.remove(&m);
                } else {
                    *existing = s;
                }
            }
            None => {
                self.terms.insert(m, c);
            }
        }
    }

    pub fn add(&self, other: &Self) -> Self {
        assert_eq!(self.nvars, other.nvars, "Poly2::add: nvars mismatch");
        let mut out = self.clone();
        for (m, c) in &other.terms {
            out.add_term(m.clone(), *c);
        }
        out
    }

    pub fn mul(&self, other: &Self) -> Self {
        assert_eq!(self.nvars, other.nvars, "Poly2::mul: nvars mismatch");
        let mut out = Self::zero(self.nvars);
        for (m1, c1) in &self.terms {
            for (m2, c2) in &other.terms {
                // F2 coefficient product (stored coefficients are always 1).
                let c = *c1 & *c2;
                if c == 0 {
                    continue;
                }
                let m: Mono = m1.iter().zip(m2.iter()).map(|(&a, &b)| a + b).collect();
                out.add_term(m, c);
            }
        }
        out
    }

    pub fn pow(&self, e: u32) -> Self {
        let mut base = self.clone();
        let mut acc = Self::one(self.nvars);
        let mut n = e;
        while n > 0 {
            if n & 1 == 1 {
                acc = acc.mul(&base);
            }
            base = base.mul(&base);
            n >>= 1;
        }
        acc
    }
}

/// A rational function `num/den` over `F2[x_0..x_{nvars-1}]`.  The denominator
/// is normalised to be non-zero; no cancellation between numerator and
/// denominator is performed (the height probe only needs the denominator
/// ideal's generators, and over-estimating by common factors is harmless for
/// an upper-bound degree reading — but the recurrence is built to keep
/// numerators/denominators coprime in practice because the base-case
/// determinant is coprime to the `(x_i+x_j)` denominator).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct RatFn {
    pub num: Poly2,
    pub den: Poly2,
}

impl RatFn {
    pub fn poly(p: Poly2) -> Self {
        let n = p.nvars();
        Self { num: p, den: Poly2::one(n) }
    }

    pub fn zero(nvars: usize) -> Self {
        Self { num: Poly2::zero(nvars), den: Poly2::one(nvars) }
    }

    pub fn one(nvars: usize) -> Self {
        Self { num: Poly2::one(nvars), den: Poly2::one(nvars) }
    }

    pub fn var(nvars: usize, i: usize) -> Self {
        Self::poly(Poly2::var(nvars, i))
    }

    pub fn is_zero(&self) -> bool {
        self.num.is_zero()
    }

    pub fn add(&self, other: &Self) -> Self {
        // (a.num*b.den + b.num*a.den) / (a.den*b.den)
        let num = self.num.mul(&other.den).add(&other.num.mul(&self.den));
        let den = self.den.mul(&other.den);
        Self { num, den }
    }

    pub fn mul(&self, other: &Self) -> Self {
        Self { num: self.num.mul(&other.num), den: self.den.mul(&other.den) }
    }

    pub fn square(&self) -> Self {
        self.mul(self)
    }

    pub fn inv(&self) -> Self {
        assert!(!self.is_zero(), "RatFn::inv of zero");
        Self { num: self.den.clone(), den: self.num.clone() }
    }

    /// Total degree of the denominator (a proxy for the height contribution).
    pub fn den_degree(&self) -> u32 {
        self.den.total_degree()
    }

    pub fn pow(&self, e: u32) -> Self {
        Self { num: self.num.pow(e), den: self.den.pow(e) }
    }

    /// The constant field element `c` of F2 as a rational function.
    pub fn const_f2(c: u8, nvars: usize) -> Self {
        if c == 0 {
            Self::zero(nvars)
        } else {
            Self::one(nvars)
        }
    }
}

// ---------------------------------------------------------------------------
// Symbolic rank-2 elliptic-net evaluator (generic coordinates).
// ---------------------------------------------------------------------------

/// Variable layout of the symbolic ring: `x1, y1, z1, x2, y2, z2`.  The
/// Stange normalization used by the concrete evaluator (`Ecc2k130Net2::new`)
/// sets `Z(P) = x1` and `Z(Q) = x2`, so the symbolic net aliases
/// `ZV1 = XV1` and `ZV2 = XV2` instead of using fresh variables; the net
/// values are therefore rational functions of the four coordinates
/// `(x1, y1, x2, y2)` over F2.
pub const XV1: usize = 0;
pub const YV1: usize = 1;
pub const ZV1: usize = XV1;
pub const XV2: usize = 3;
pub const YV2: usize = 4;
pub const ZV2: usize = XV2;
/// Number of ring variables (z1/z2 alias x1/x2 but keep distinct slots so
/// monomial bookkeeping stays uniform).
pub const NVARS: usize = 6;

/// A generic rank-2 elliptic net over the rational-function field
/// `F2(x1,y1,x2,y2)`, mirroring `Ecc2k130Net2`'s recurrence:
/// confluent-determinant base case (`w_det`, indices |a|,|b| <= 4) plus the
/// characteristic-2 parity reduction (`eval_uncached`).  The curve coefficient
/// `a` of `y^2 + xy = x^3 + a x^2 + b` is an F2 constant (0 or 1).
pub struct SymbolicNet {
    a: RatFn,
    memo: BTreeMap<(i64, i64), RatFn>,
    pub calls: u64,
}

impl SymbolicNet {
    pub fn new(a_const: u8) -> Self {
        Self {
            a: RatFn::const_f2(a_const, NVARS),
            memo: BTreeMap::new(),
            calls: 0,
        }
    }

    /// `W_{(a,b)}` at signed integer indices, as a rational function of the
    /// coordinates.  Mirrors `Ecc2k130Net2::w` (char 2: `W_{-v} = W_v`).
    pub fn w(&mut self, a: i64, b: i64) -> RatFn {
        if a == 0 && b == 0 {
            return RatFn::zero(NVARS);
        }
        if a < 0 && b < 0 {
            return self.w(-a, -b);
        }
        let key = (a, b);
        if let Some(v) = self.memo.get(&key) {
            return v.clone();
        }
        self.calls += 1;
        let val = self.eval_uncached(a, b);
        self.memo.insert(key, val.clone());
        val
    }

    fn eval_uncached(&mut self, a: i64, b: i64) -> RatFn {
        if a.abs() <= 4 && b.abs() <= 4 {
            return self.w_det(a, b);
        }
        let a_even = a % 2 == 0;
        let b_even = b % 2 == 0;
        let (ba, bb): (i64, i64) = if a_even && b_even {
            (2, 0)
        } else {
            (if a_even { 0 } else { 1 }, if b_even { 0 } else { 1 })
        };
        let ua = (a + ba) / 2;
        let ub = (b + bb) / 2;
        let wa = (a - ba) / 2;
        let wb = (b - bb) / 2;

        let z1 = RatFn::var(NVARS, ZV1);
        let z1_inv = z1.inv();

        let up = self.w(ua + 1, ub);
        let um = self.w(ua - 1, ub);
        let wp = self.w(wa + 1, wb);
        let wm = self.w(wa - 1, wb);
        let wu = self.w(ua, ub);
        let ww = self.w(wa, wb);

        // Characteristic two: minus equals plus.
        let a1 = up.mul(&um);
        let a2 = ww.square();
        let b1 = wp.mul(&wm);
        let b2 = wu.square();
        let term1 = a1.mul(&a2);
        let term2 = b1.mul(&b2);
        let num = term1.add(&term2);
        if ba == 2 && bb == 0 {
            num.mul(&z1_inv)
        } else {
            num
        }
    }

    /// Confluent determinant formula (3.2) for a small signed index vector.
    /// Mirrors `Ecc2k130Net2::w_det`: `W = det * z_factor / denom` with
    /// `z_factor = prod z_e^(m_e(m_e-1)/2)` and `denom = prod (x_j+x_i)^(m_i
    /// m_j)` over same-sign entry pairs.
    fn w_det(&self, a: i64, b: i64) -> RatFn {
        if a == 0 && b == 0 {
            return RatFn::zero(NVARS);
        }
        struct Entry {
            x: RatFn,
            y: RatFn,
            z: RatFn,
            eps_negative: bool,
            m: usize,
        }
        let mut entries: Vec<Entry> = Vec::new();
        if a != 0 {
            let m = a.unsigned_abs() as usize;
            entries.push(Entry {
                x: RatFn::var(NVARS, XV1),
                y: RatFn::var(NVARS, YV1),
                z: RatFn::var(NVARS, ZV1),
                eps_negative: a < 0,
                m,
            });
        }
        if b != 0 {
            let m = b.unsigned_abs() as usize;
            entries.push(Entry {
                x: RatFn::var(NVARS, XV2),
                y: RatFn::var(NVARS, YV2),
                z: RatFn::var(NVARS, ZV2),
                eps_negative: b < 0,
                m,
            });
        }

        let u: usize = entries.iter().map(|e| e.m).sum();
        let basis = basis_functions(u);
        let mut mat = vec![vec![RatFn::zero(NVARS); u]; u];
        let mut row = 0usize;
        let mut z_factor = RatFn::one(NVARS);
        for e in &entries {
            let eta = eta_coeffs(&self.a, &e.x, &e.y, &e.z, e.eps_negative, e.m);
            for h in 0..e.m {
                for (col, &(pow_x, has_y)) in basis.iter().enumerate() {
                    let xpoly = x_power_coeffs(&e.x, pow_x, e.m);
                    let coeff = if !has_y {
                        xpoly[h].clone()
                    } else {
                        let mut acc = RatFn::zero(NVARS);
                        for j in 0..=h {
                            let term = xpoly[h - j].mul(&eta[j]);
                            acc = acc.add(&term);
                        }
                        acc
                    };
                    mat[row][col] = coeff;
                }
                row += 1;
            }
            let hi = e.m * (e.m - 1) / 2;
            z_factor = z_factor.mul(&e.z.pow(hi as u32));
        }

        let det = det_sym(mat);
        // Denominator: pairs of entries with the same integer sign.
        let mut denom = RatFn::one(NVARS);
        for i in 0..entries.len() {
            for j in (i + 1)..entries.len() {
                if entries[i].eps_negative == entries[j].eps_negative {
                    let diff = entries[j].x.add(&entries[i].x);
                    let exp = (entries[i].m * entries[j].m) as u32;
                    denom = denom.mul(&diff.pow(exp));
                }
            }
        }
        let num = det.mul(&z_factor);
        assert!(!denom.is_zero(), "equal x-coordinates in symbolic determinant base case");
        num.mul(&denom.inv())
    }
}

/// Coefficients of `(x+w)^power` through `w^(m-1)` in characteristic two
/// (mirror of `Ecc2k130Net2::x_power_coeffs`, over rational functions).
fn x_power_coeffs(x: &RatFn, power: usize, m: usize) -> Vec<RatFn> {
    let mut out = vec![RatFn::zero(NVARS); m];
    if m == 0 {
        return out;
    }
    for h in 0..=((m - 1).min(power)) {
        if !binom_mod2(power, h) {
            continue;
        }
        out[h] = x.pow((power - h) as u32);
    }
    out
}

/// Basis functions of the confluent determinant (mirror of
/// `Ecc2k130Net2::basis_functions`).
fn basis_functions(u: usize) -> Vec<(usize, bool)> {
    let mut v = Vec::with_capacity(u);
    if u == 0 {
        return v;
    }
    v.push((0usize, false));
    let mut order = 2usize;
    while v.len() < u {
        if order.is_multiple_of(2) {
            v.push((order / 2, false));
        } else {
            v.push(((order - 3) / 2, true));
        }
        order += 1;
    }
    v
}

/// `C(n,k) mod 2` (mirror of `Ecc2k130Net2::binom_mod2`).
fn binom_mod2(n: usize, k: usize) -> bool {
    if k > n {
        return false;
    }
    let mut c = 1u128;
    for i in 1..=k {
        c = c * ((n - k + i) as u128) / (i as u128);
    }
    c & 1 == 1
}

/// Formal ordinate expansion at `eps*R` in `w = x - x_R`, through `m-1`
/// (mirror of `Ecc2k130Net2::eta_coeffs`, over rational functions; `a` is the
/// curve coefficient as an F2 constant rational function).
fn eta_coeffs(
    a: &RatFn,
    x: &RatFn,
    y: &RatFn,
    z: &RatFn,
    eps_negative: bool,
    m: usize,
) -> Vec<RatFn> {
    let mut b = vec![RatFn::zero(NVARS); m];
    if m == 0 {
        return b;
    }
    // -R has ordinate -L(x)-y = x+y in characteristic two.
    b[0] = if eps_negative { x.add(y) } else { y.clone() };
    let x2 = x.square();
    // N(x+w) = (x+w)^3 + a*(x+w)^2 + 1.
    // char 2: coeff w^1 = x^2, coeff w^2 = x + a, coeff w^3 = 1.
    let n1 = x2;
    let n2 = if a.is_zero() { x.clone() } else { x.add(a) };
    let n3 = RatFn::one(NVARS);
    let pref = z.inv(); // eps*Z/E = Z/Z^2 = 1/Z
    for h in 1..m {
        let nh = match h {
            1 => n1.clone(),
            2 => n2.clone(),
            3 => n3.clone(),
            _ => RatFn::zero(NVARS),
        };
        // -a1*b_{h-1}; in char 2 and a1=1 this is +b_{h-1}.
        let mut inside = nh.add(&b[h - 1]);
        for j in 1..h {
            let term = b[j].mul(&b[h - j]);
            inside = inside.add(&term);
        }
        b[h] = inside.mul(&pref);
    }
    b
}

/// Determinant of a matrix of rational functions by Gaussian elimination
/// (mirror of `Ecc2k130Net2::determinant`; char 2, so row swaps carry no
/// sign).
fn det_sym(mut a: Vec<Vec<RatFn>>) -> RatFn {
    let n = a.len();
    let mut det = RatFn::one(NVARS);
    for i in 0..n {
        let mut pivot = i;
        while pivot < n && a[pivot][i].is_zero() {
            pivot += 1;
        }
        if pivot == n {
            return RatFn::zero(NVARS);
        }
        if pivot != i {
            a.swap(pivot, i);
        }
        let piv = a[i][i].clone();
        det = det.mul(&piv);
        let inv = piv.inv();
        for j in (i + 1)..n {
            if a[j][i].is_zero() {
                continue;
            }
            let factor = a[j][i].mul(&inv);
            for k in i..n {
                let term = factor.mul(&a[i][k]);
                a[j][k] = a[j][k].add(&term);
            }
        }
    }
    det
}

/// Structural degree bound for the denominator of `W(a,b)` as a rational
/// function of the coordinates, read off the confluent-determinant formula
/// (3.2) and the parity recursion WITHOUT computing any determinant.
///
/// Base case (|a|,|b| <= 4): every matrix entry of block `e` has denominator
/// dividing `z_e^(m_e-1)` (the ordinate expansion `eta[j]` carries `z_e^-j`,
/// `j <= m_e-1`; the x-power entries are polynomials), so the determinant is
/// `poly / prod_e z_e^(m_e(m_e-1))`, and
/// `W = det * prod_e z_e^(m_e(m_e-1)/2) / prod_{same-sign i<j} (x_i+x_j)^(m_i m_j)`.
/// Hence the denominator of `W` divides
/// `prod_e z_e^(m_e(m_e-1)) * prod_{same-sign i<j} (x_i+x_j)^(m_i m_j)`
/// (the z-factors in the numerator can only cancel, never create poles).
///
/// Parity step: `W(a,b) = (W_{u+}W_{u-}W_{w,w}^2 + W_{w+}W_{w-}W_{u,u}^2) /
/// z_1^delta` with `delta = 1` iff `(ba,bb) = (2,0)`, so the denominator
/// degree bound is the sum of the six sub-bounds (each squared term counted
/// twice) plus `delta`.
///
/// This is the exact analogue of the Lean `NetHeight` pair/ward propagation,
/// but with the chart-type denominator factors `(x_i+x_j)` and `z_e` explicit
/// instead of the worst-case `cap` bound.
pub fn struct_den_bound(a: i64, b: i64, memo: &mut BTreeMap<(i64, i64), u64>) -> u64 {
    if let Some(&bound) = memo.get(&(a, b)) {
        return bound;
    }
    let aa = a.abs();
    let bb = b.abs();
    let bound = if aa <= 4 && bb <= 4 {
        if aa == 0 && bb == 0 {
            0
        } else {
            // entries: (m, eps_negative) per nonzero coordinate
            let mut ms: Vec<(i64, bool)> = Vec::new();
            if aa != 0 {
                ms.push((aa, a < 0));
            }
            if bb != 0 {
                ms.push((bb, b < 0));
            }
            let mut bnd = 0u64;
            for &(m, _) in &ms {
                bnd += (m * (m - 1)) as u64;
            }
            for i in 0..ms.len() {
                for j in (i + 1)..ms.len() {
                    if ms[i].1 == ms[j].1 {
                        bnd += (ms[i].0 * ms[j].0) as u64;
                    }
                }
            }
            bnd
        }
    } else {
        let a_even = a % 2 == 0;
        let b_even = b % 2 == 0;
        let (ba, bb2): (i64, i64) = if a_even && b_even {
            (2, 0)
        } else {
            (if a_even { 0 } else { 1 }, if b_even { 0 } else { 1 })
        };
        let ua = (a + ba) / 2;
        let ub = (b + bb2) / 2;
        let wa = (a - ba) / 2;
        let wb = (b - bb2) / 2;
        let b_up_p = struct_den_bound(ua + 1, ub, memo);
        let b_up_m = struct_den_bound(ua - 1, ub, memo);
        let b_wa_p = struct_den_bound(wa + 1, wb, memo);
        let b_wa_m = struct_den_bound(wa - 1, wb, memo);
        let b_uu = struct_den_bound(ua, ub, memo);
        let b_ww = struct_den_bound(wa, wb, memo);
        b_up_p + b_up_m + 2 * b_ww + b_wa_p + b_wa_m + 2 * b_uu
            + if ba == 2 && bb2 == 0 { 1 } else { 0 }
    };
    memo.insert((a, b), bound);
    bound
}

/// Maximum structural denominator degree bound over the rank-2 "shorts"
/// (one axis in `[-6,6]`, the other in `[-1,1]`), the rank-2 analogue of the
/// Lean `shorts o` finset.  Returns the per-index bounds together with the
/// maximum.
pub fn struct_den_bounds_rank2_shorts() -> (Vec<((i64, i64), u64)>, u64) {
    let mut memo = BTreeMap::new();
    let mut out = Vec::new();
    let mut max_bound = 0u64;
    for ia in -6i64..=6 {
        for ib in -1i64..=1 {
            let bound = struct_den_bound(ia, ib, &mut memo);
            max_bound = max_bound.max(bound);
            out.push(((ia, ib), bound));
        }
    }
    for ia in -1i64..=1 {
        for ib in -6i64..=6 {
            let bound = struct_den_bound(ia, ib, &mut memo);
            max_bound = max_bound.max(bound);
            out.push(((ia, ib), bound));
        }
    }
    (out, max_bound)
}

/// Evaluate a symbolic polynomial at concrete F2m values (one per ring
/// variable), in the field `F_{2^m}` defined by `irr`.
pub fn eval_poly2_at(p: &Poly2, vals: &[F2mElement], irr: &IrreduciblePoly) -> F2mElement {
    assert_eq!(p.nvars(), vals.len(), "eval_poly2_at: variable count mismatch");
    let m = irr.degree;
    let mut acc = F2mElement::zero(m);
    for (mono, _) in &p.terms {
        let mut term = F2mElement::one(m);
        for (i, &e) in mono.iter().enumerate() {
            let mut base = vals[i].clone();
            let mut n = e;
            while n > 0 {
                if n & 1 == 1 {
                    term = term.mul(&base, irr);
                }
                base = base.square(irr);
                n >>= 1;
            }
        }
        acc = acc.add(&term);
    }
    acc
}

/// True if the denominator of `r` vanishes at the concrete point `vals`
/// (a removable singularity of the unreduced representation, not of the
/// rational function itself).
pub fn den_vanishes_at(r: &RatFn, vals: &[F2mElement], irr: &IrreduciblePoly) -> bool {
    eval_poly2_at(&r.den, vals, irr).is_zero()
}

/// Evaluate a symbolic rational function at concrete F2m values.  Panics if
/// the denominator vanishes at the point (the caller must choose points away
/// from the poles, exactly as the concrete evaluator asserts).
pub fn eval_ratfn_at(r: &RatFn, vals: &[F2mElement], irr: &IrreduciblePoly) -> F2mElement {
    let num = eval_poly2_at(&r.num, vals, irr);
    let den = eval_poly2_at(&r.den, vals, irr);
    let den_inv = den.flt_inverse(irr).expect("symbolic denominator vanishes at evaluation point");
    num.mul(&den_inv, irr)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::binary_ecc::curve::{BinaryCurve, BinaryPoint};
    use crate::binary_ecc::f2m::{F2mElement, IrreduciblePoly};
    use crate::cryptanalysis::ecc2k130_l12::{Ecc2k130Net2, F2Ctx};
    use num_bigint::{BigInt, BigUint};
    use num_traits::{One, Zero};

    #[test]
    fn poly2_f2_arithmetic_is_correct() {
        let n = 2;
        let x = Poly2::var(n, 0);
        let y = Poly2::var(n, 1);
        // x + x = 0 in F2.
        assert!(x.add(&x).is_zero());
        // x*y has total degree 2.
        let xy = x.mul(&y);
        assert_eq!(xy.total_degree(), 2);
        // (x+y)^2 = x^2 + y^2 in F2 (Frobenius).
        let s = x.add(&y);
        let sq = s.mul(&s);
        let x2 = x.mul(&x);
        let y2 = y.mul(&y);
        assert_eq!(sq, x2.add(&y2));
    }

    #[test]
    fn ratfn_field_laws() {
        let n = 2;
        let x = RatFn::var(n, 0);
        let y = RatFn::var(n, 1);
        // x * (1/x) = x/x (uncancelled: numerator x, denominator x).
        let inv_x = x.inv();
        let prod = x.mul(&inv_x);
        assert_eq!(prod.num, x.num);
        assert_eq!(prod.den, x.num);
        // (x+y) + (x+y) = 0 in F2 (char 2).
        let s = x.add(&y);
        assert!(s.add(&s).is_zero());
        // x + x = 0 (additive inverse is self in char 2).
        assert!(x.add(&x).is_zero());
        // multiplication distributes: x*(y+1) = x*y + x.
        let one = RatFn::one(n);
        let lhs = x.mul(&y.add(&one));
        let rhs = x.mul(&y).add(&x);
        assert_eq!(lhs.num, rhs.num);
        assert_eq!(lhs.den, rhs.den);
    }

    /// Cross-check the symbolic net against the concrete F2m evaluator on the
    /// scaled Koblitz curve `y^2 + xy = x^3 + a x^2 + 1` over `F_{2^8}`: for
    /// two distinct curve points P, Q and a battery of signed indices, the
    /// symbolic rational function `W(a,b)` evaluated at `(x1,y1,x1,x2,y2,x2)`
    /// must equal `Ecc2k130Net2::w(a,b)`.  Exercises both the confluent
    /// determinant base case (|a|,|b| <= 4) and the parity reduction.
    fn cross_check_symbolic_vs_concrete(a_const: u8) {
        let irr = IrreduciblePoly::deg_8();
        let ctx = F2Ctx { irr: &irr, m: 8 };
        let a_coeff = F2mElement::from_biguint(&BigUint::from(a_const), 8);
        let b_coeff = F2mElement::one(8);
        let curve = BinaryCurve {
            m: 8,
            irreducible: irr.clone(),
            a: a_coeff,
            b: b_coeff,
            generator: BinaryPoint::Infinity,
            order: BigUint::zero(),
            cofactor: BigUint::one(),
        };
        // Scan for two curve points with distinct nonzero x-coordinates
        // (away from the determinant poles x1+x2=0 and Z(P)=0).  Points come
        // in pairs (x,y),(x,y+x) in char 2, so take one point per x value.
        let mut pts: Vec<(F2mElement, F2mElement)> = Vec::new();
        for xi in 1u64..256 {
            let x = F2mElement::from_biguint(&BigUint::from(xi), 8);
            let mut found_here: Option<F2mElement> = None;
            for yi in 0u64..256 {
                let y = F2mElement::from_biguint(&BigUint::from(yi), 8);
                let lhs = ctx.add(&ctx.square(&y), &ctx.mul(&x, &y));
                let x3 = ctx.mul(&ctx.square(&x), &x);
                let ax2 = ctx.mul(&ctx.square(&x), &curve.a);
                let rhs = ctx.add(&ctx.add(&x3, &ax2), &curve.b);
                if lhs == rhs {
                    found_here = Some(y);
                    break;
                }
            }
            if let Some(y) = found_here {
                pts.push((x.clone(), y));
            }
            if pts.len() >= 2 {
                break;
            }
        }
        assert!(pts.len() >= 2, "need two curve points for the cross-check");
        let (x1, y1) = pts[0].clone();
        let (x2, y2) = pts[1].clone();
        assert_ne!(x1, x2, "cross-check points must have distinct x");

        // Candidate evaluation point sets.  The unreduced determinant
        // representation carries removable singularities, so some indices'
        // symbolic denominators vanish at the on-curve pair; fall back to a
        // random independent F_{2^8} quadruple (deterministic seed).
        struct Candidate<'a> {
            label: String,
            vals: [F2mElement; 6],
            net: Ecc2k130Net2<'a>,
        }
        let mut candidates: Vec<Candidate> = Vec::new();
        {
            let p = BinaryPoint::Affine { x: x1.clone(), y: y1.clone() };
            let q = BinaryPoint::Affine { x: x2.clone(), y: y2.clone() };
            candidates.push(Candidate {
                label: "on-curve".to_string(),
                vals: [x1.clone(), y1.clone(), x1.clone(), x2.clone(), y2.clone(), x2.clone()],
                net: Ecc2k130Net2::new(&curve, p, q),
            });
        }
        {
            let rx1 = F2mElement::from_biguint(&BigUint::from(1001u64), 8);
            let ry1 = F2mElement::from_biguint(&BigUint::from(1002u64), 8);
            let rx2 = F2mElement::from_biguint(&BigUint::from(1003u64), 8);
            let ry2 = F2mElement::from_biguint(&BigUint::from(1004u64), 8);
            let vals = [rx1.clone(), ry1.clone(), rx1.clone(), rx2.clone(), ry2.clone(), rx2.clone()];
            let p = BinaryPoint::Affine { x: vals[0].clone(), y: vals[1].clone() };
            let q = BinaryPoint::Affine { x: vals[3].clone(), y: vals[4].clone() };
            candidates.push(Candidate {
                label: "random F2^8".to_string(),
                vals,
                net: Ecc2k130Net2::new(&curve, p, q),
            });
        }

        let mut sym = SymbolicNet::new(a_const);
        let indices: &[(i64, i64)] = &[
            // confluent-determinant base cases with |a|+|b| <= 5 (fast in
            // debug; larger determinants live in the ignored release probe)
            (1, 0), (0, 1), (1, 1), (2, 0), (0, 2), (1, 2), (2, 1), (2, 2),
            (3, 1), (4, 0), (0, 4), (2, 3),
            // parity reduction (recurse to base cases with |a|+|b| <= 5)
            (5, 1), (6, 1), (6, -1), (-2, 3), (-1, -1), (7, 2),
            (6, 0), (0, 6), (5, 0), (0, 5),
        ];
        for &(ia, ib) in indices {
            let rat = sym.w(ia, ib);
            let mut evaluated = false;
            for cand in candidates.iter_mut() {
                if den_vanishes_at(&rat, &cand.vals, cand.net.ctx.irr) {
                    continue;
                }
                let got = eval_ratfn_at(&rat, &cand.vals, cand.net.ctx.irr);
                let want = cand.net.w(&BigInt::from(ia), &BigInt::from(ib));
                assert_eq!(got, want, "symbolic net W({},{}) != concrete W({},{}) at {}", ia, ib, ia, ib, cand.label);
                evaluated = true;
                break;
            }
            assert!(evaluated, "no candidate point avoids the poles at W({}, {})", ia, ib);
        }
    }

    #[test]
    fn symbolic_net_matches_concrete_koblitz_a0() {
        cross_check_symbolic_vs_concrete(0u8);
    }

    #[test]
    fn symbolic_net_matches_concrete_curve_a1() {
        cross_check_symbolic_vs_concrete(1u8);
    }

    /// Structural denominator degree bounds for the rank-2 shorts: the
    /// denominator of `W(a,b)` divides a product of powers of the `z_e` and
    /// of the `(x_i+x_j)` chart factors (confluent-determinant formula 3.2 +
    /// parity recursion), so its true degree is bounded by a small constant —
    /// the chart-type structure, in contrast to the worst-case `cap` bound of
    /// the Lean certificate (~2^224 bits for the rank-11 certificate).
    #[test]
    fn symbolic_net_structural_denominator_bounds_on_shorts() {
        let (bounds, max_bound) = struct_den_bounds_rank2_shorts();
        // Hand-computed spot checks of the formula.
        let mut memo = BTreeMap::new();
        assert_eq!(struct_den_bound(4, 4, &mut memo), 40); // 12+12+16
        assert_eq!(struct_den_bound(3, 3, &mut memo), 21); // 6+6+9
        assert_eq!(struct_den_bound(2, 2, &mut memo), 8); // 2+2+4
        assert_eq!(struct_den_bound(4, 3, &mut memo), 30); // 12+6+12
        assert_eq!(struct_den_bound(3, 0, &mut memo), 6); // single entry m=3
        assert_eq!(struct_den_bound(6, 1, &mut memo), 64); // parity recursion
        assert_eq!(struct_den_bound(0, 0, &mut memo), 0);
        // The whole rank-2 short set stays chart-type (small degree).
        assert!(max_bound < 1000, "structural bound unexpectedly large: {}", max_bound);
        assert_eq!(bounds.len(), 78); // 13*3 + 3*13 (9 duplicates kept)
    }

    /// Instrumented per-index probe: times the symbolic evaluation of each
    /// index and reports the rational-function size (numerator/denominator
    /// term counts and denominator degree), alongside the agreement check.
    /// Evaluation points are chosen pole-aware: the unreduced determinant
    /// representation can carry removable singularities (denominator factors
    /// that vanish at a point while the rational function itself is finite),
    /// so each index is evaluated at the first candidate point set whose
    /// symbolic denominator does not vanish.  Candidate sets: the on-curve
    /// F_{2^8} pair, three random independent F_{2^8} quadruples, and three
    /// random independent F_{2^127} quadruples (vanishing probability
    /// ~ den_deg / 2^127).  Run with
    /// `cargo test --release --lib symbolic_net_index_timing_probe -- --ignored --nocapture`.
    #[test]
    #[ignore]
    fn symbolic_net_index_timing_probe() {
        use std::time::Instant;
        let irr8 = IrreduciblePoly::deg_8();
        let ctx8 = F2Ctx { irr: &irr8, m: 8 };
        let a_coeff8 = F2mElement::from_biguint(&BigUint::from(0u64), 8);
        let b_coeff8 = F2mElement::one(8);
        let curve8 = BinaryCurve {
            m: 8,
            irreducible: irr8.clone(),
            a: a_coeff8,
            b: b_coeff8,
            generator: BinaryPoint::Infinity,
            order: BigUint::zero(),
            cofactor: BigUint::one(),
        };
        // On-curve F_{2^8} point pair (one point per x, distinct x).
        let mut pts: Vec<(F2mElement, F2mElement)> = Vec::new();
        for xi in 1u64..256 {
            let x = F2mElement::from_biguint(&BigUint::from(xi), 8);
            let mut found_here: Option<F2mElement> = None;
            for yi in 0u64..256 {
                let y = F2mElement::from_biguint(&BigUint::from(yi), 8);
                let lhs = ctx8.add(&ctx8.square(&y), &ctx8.mul(&x, &y));
                let x3 = ctx8.mul(&ctx8.square(&x), &x);
                let ax2 = ctx8.mul(&ctx8.square(&x), &curve8.a);
                let rhs = ctx8.add(&ctx8.add(&x3, &ax2), &curve8.b);
                if lhs == rhs {
                    found_here = Some(y);
                    break;
                }
            }
            if let Some(y) = found_here {
                pts.push((x.clone(), y));
            }
            if pts.len() >= 2 {
                break;
            }
        }
        let (x1_8, y1_8) = pts[0].clone();
        let (x2_8, y2_8) = pts[1].clone();

        // Candidate evaluation point sets: (label, vals, concrete net).
        // vals layout: [x1, y1, z1=x1, x2, y2, z2=x2].
        struct Candidate<'a> {
            label: String,
            vals: [F2mElement; 6],
            net: Ecc2k130Net2<'a>,
        }
        // The F_{2^127} curve is shared by all large-field candidates so the
        // borrowed references outlive the candidate vector.
        let irr127 = IrreduciblePoly::deg_127();
        let curve127 = BinaryCurve {
            m: 127,
            irreducible: irr127.clone(),
            a: F2mElement::zero(127),
            b: F2mElement::one(127),
            generator: BinaryPoint::Infinity,
            order: BigUint::zero(),
            cofactor: BigUint::one(),
        };
        let mut candidates: Vec<Candidate> = Vec::new();
        // (A) on-curve F_{2^8} pair.
        {
            let p = BinaryPoint::Affine { x: x1_8.clone(), y: y1_8.clone() };
            let q = BinaryPoint::Affine { x: x2_8.clone(), y: y2_8.clone() };
            candidates.push(Candidate {
                label: "on-curve F2^8".to_string(),
                vals: [x1_8.clone(), y1_8.clone(), x1_8.clone(), x2_8.clone(), y2_8.clone(), x2_8.clone()],
                net: Ecc2k130Net2::new(&curve8, p, q),
            });
        }
        // (B) random independent F_{2^8} quadruples (deterministic seeds).
        for seed in 1u64..=3 {
            let x1 = F2mElement::from_biguint(&BigUint::from(1000 * seed + 1), 8);
            let y1 = F2mElement::from_biguint(&BigUint::from(1000 * seed + 2), 8);
            let x2 = F2mElement::from_biguint(&BigUint::from(1000 * seed + 3), 8);
            let y2 = F2mElement::from_biguint(&BigUint::from(1000 * seed + 4), 8);
            let vals = [x1.clone(), y1.clone(), x1.clone(), x2.clone(), y2.clone(), x2.clone()];
            let p = BinaryPoint::Affine { x: vals[0].clone(), y: vals[1].clone() };
            let q = BinaryPoint::Affine { x: vals[3].clone(), y: vals[4].clone() };
            candidates.push(Candidate {
                label: format!("random F2^8 #{}", seed),
                vals,
                net: Ecc2k130Net2::new(&curve8, p, q),
            });
        }
        // (C) random independent F_{2^127} quadruples (vanishing ~ 0).
        for seed in 1u64..=3 {
            let x1 = F2mElement::from_biguint(&BigUint::from(9000 * seed + 1), 127);
            let y1 = F2mElement::from_biguint(&BigUint::from(9000 * seed + 2), 127);
            let x2 = F2mElement::from_biguint(&BigUint::from(9000 * seed + 3), 127);
            let y2 = F2mElement::from_biguint(&BigUint::from(9000 * seed + 4), 127);
            let vals = [x1.clone(), y1.clone(), x1.clone(), x2.clone(), y2.clone(), x2.clone()];
            let p = BinaryPoint::Affine { x: vals[0].clone(), y: vals[1].clone() };
            let q = BinaryPoint::Affine { x: vals[3].clone(), y: vals[4].clone() };
            candidates.push(Candidate {
                label: format!("random F2^127 #{}", seed),
                vals,
                net: Ecc2k130Net2::new(&curve127, p, q),
            });
        }

        let mut sym = SymbolicNet::new(0u8);
        let mut bound_memo = BTreeMap::new();
        let indices: &[(i64, i64)] = &[
            // confluent-determinant base cases (|a|,|b| <= 4)
            (1, 0), (0, 1), (1, 1), (2, 0), (0, 2), (1, 2), (2, 1), (2, 2),
            (3, 1), (3, 3), (4, 3), (4, 0), (0, 4), (2, 3), (4, 4),
            // parity reduction (some |index| > 4)
            (5, 1), (6, 1), (6, -1), (5, 3), (-2, 3), (-1, -1), (7, 2),
            (6, 0), (0, 6), (5, 0), (0, 5),
        ];
        for &(ia, ib) in indices {
            let t0 = Instant::now();
            let rat = sym.w(ia, ib);
            let sym_ms = t0.elapsed().as_millis();
            let num_terms = rat.num.n_terms();
            let den_terms = rat.den.n_terms();
            let den_deg = rat.den.total_degree();
            let struct_bound = struct_den_bound(ia, ib, &mut bound_memo);
            // Pole-aware evaluation: first candidate whose symbolic
            // denominator does not vanish.
            let mut agreed_at = None;
            for cand in candidates.iter_mut() {
                if den_vanishes_at(&rat, &cand.vals, cand.net.ctx.irr) {
                    continue;
                }
                let t1 = Instant::now();
                let got = eval_ratfn_at(&rat, &cand.vals, cand.net.ctx.irr);
                let want = cand.net.w(&BigInt::from(ia), &BigInt::from(ib));
                let agree = got == want;
                let eval_ms = t1.elapsed().as_millis();
                println!(
                    "W({},{}): sym={}ms num_terms={} den_terms={} den_deg={} struct_bound={} agree={} at {} (eval {}ms)",
                    ia, ib, sym_ms, num_terms, den_terms, den_deg, struct_bound, agree, cand.label, eval_ms
                );
                assert!(agree, "mismatch at W({}, {}) using {}", ia, ib, cand.label);
                agreed_at = Some(cand.label.clone());
                break;
            }
            assert!(agreed_at.is_some(), "no candidate point avoids the poles at W({}, {})", ia, ib);
        }
    }
}