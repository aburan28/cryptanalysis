//! **ZS-5: measured dimension prefactor of one lattice Gaussian sum, by the
//! recursion of Appendix A (Theorem A.1) and the box reduction of Lemma 9.2 of
//! K. Zhang, "Elliptic Curve Discrete Logarithms in L[1/2] Time"
//! (preprint 2026-12-16).**
//!
//! Two layers, both exact-arithmetic and counted.
//!
//! 1. **Appendix A (measured).** `evaluate` computes
//!    `S = sum_{z in Z^s} exp(-pi |z - a|_A^2) e(Q(z))` (`A` rational positive
//!    definite, `Q` a rational quadratic) by the paper's Section A.4 recursion:
//!    split `z = 2x + eps`, form the Gram entries `S_eps conj(S_eta)` by
//!    Poisson summation in one variable (a rank-`2s` linear-phase sum
//!    `T(G, F, c, xi)` averaged over the `2^s` parity phases `rho`), recurse on
//!    the single child of largest diagonal entry, and divide. Each rank-`2s`
//!    linear-phase sum is the Section A.1 doubling over the `2 * 2^r` half
//!    translates `S_{h,a}`, started from closest points (A.2) at `tau = 2^J`.
//!    Arithmetic is exact rational for all lattice data and fixed-point
//!    big-integer complex numbers for the Gaussian tables; every real
//!    multiplication, addition and rational operation is counted in `Stats`.
//!
//! 2. **Lemma 9.2 (counted, not evaluated).** `box_schedule` reproduces the
//!    schedule `W_{j+1} = ceil(40 W_j^{3/5})`, `A`, `T = A^2 + 1`,
//!    `H_T = floor(m (4T)^2 / 12)`, the level count `l`, the enumerated number
//!    of paths `2^m 3^{ml} #{u in Z_{>=0}^m : |u|^2 <= m W_l^2}` against the
//!    paper's bound `N_p = (2 3^l ceil(24 (1 + W_l)))^m`, the number of
//!    finite-Fourier frequencies per path (product of the periods
//!    `8h(m_i + 1)`), and the variable count `s + m + 2ml` of the unrestricted
//!    routine that each (path, frequency) pair calls.
//!
//! Deviations from the paper's text, all recorded in the study's `RESULT.md`:
//! the closest-vector step is an exact Fincke-Pohst enumeration on an
//! LLL-reduced basis (not the Voronoi-cell list of A.2), `R` uses the least
//! common multiple of the denominators (not their product), and the working
//! precision is `p_G` plus a guard, not the worst-case `p_0` of A.3.
//! Counts of operations do not depend on the precision except through `J`.

use std::cmp::Ordering;

use num_bigint::{BigInt, BigUint};
use num_integer::Integer;
use num_rational::BigRational;
use num_traits::{One, Signed, ToPrimitive, Zero};
use rayon::prelude::*;

/// Exact rational.
pub type Q = BigRational;
/// Rational matrix, row major.
pub type Mat = Vec<Vec<Q>>;

fn qi(n: i64) -> Q {
    Q::from_integer(BigInt::from(n))
}
fn qr(n: i64, d: i64) -> Q {
    Q::new(BigInt::from(n), BigInt::from(d))
}
fn qz(n: &BigInt) -> Q {
    Q::from_integer(n.clone())
}

// ---------------------------------------------------------------------------
// Counters
// ---------------------------------------------------------------------------

/// Operation counters of one evaluation.
#[derive(Clone, Copy, Debug, Default)]
pub struct Stats {
    /// Recursion levels that formed a Gram matrix (the stopping level excluded).
    pub levels: u64,
    /// Rank-`2s` linear-phase calls `T(G, F, c, xi)`.
    pub tcalls: u64,
    /// Closest-vector enumeration nodes (candidate coordinates tried).
    pub cvp_nodes: u64,
    /// Doubling terms `(h, a, b, tau)` whose weight was not negligible.
    pub dbl_terms: u64,
    /// Fixed-point big-integer multiplications and divisions.
    pub fx_mul: u64,
    /// Fixed-point big-integer additions.
    pub fx_add: u64,
    /// Exact rational operations (closest-vector enumeration, LLL, tables).
    pub rat_ops: u64,
}

impl Stats {
    /// Total counted ring operations.
    #[must_use]
    pub fn ring_ops(&self) -> u64 {
        self.fx_mul + self.fx_add + self.rat_ops
    }
    /// Adds another counter set.
    pub fn add(&mut self, o: &Stats) {
        self.levels += o.levels;
        self.tcalls += o.tcalls;
        self.cvp_nodes += o.cvp_nodes;
        self.dbl_terms += o.dbl_terms;
        self.fx_mul += o.fx_mul;
        self.fx_add += o.fx_add;
        self.rat_ops += o.rat_ops;
    }
}

// ---------------------------------------------------------------------------
// Fixed-point complex arithmetic
// ---------------------------------------------------------------------------

/// Fixed-point complex number (both parts scaled by `2^p`).
#[derive(Clone, Debug, Default)]
pub struct Cx {
    /// Real part.
    pub re: BigInt,
    /// Imaginary part.
    pub im: BigInt,
}

impl Cx {
    fn zero() -> Cx {
        Cx::default()
    }
    fn add(&self, o: &Cx) -> Cx {
        Cx { re: &self.re + &o.re, im: &self.im + &o.im }
    }
    fn conj(&self) -> Cx {
        Cx { re: self.re.clone(), im: -&self.im }
    }
}

/// Fixed-point context at `p` fractional bits.
pub struct Fx {
    /// Fractional bits.
    pub p: usize,
    pi: BigInt,
}

impl Fx {
    /// `pi` by Machin's formula, then the context.
    #[must_use]
    pub fn new(p: usize) -> Fx {
        let g = 24usize;
        let q = p + g;
        let atan_inv = |x: u32| -> BigInt {
            let one = BigInt::one() << q;
            let x2 = BigInt::from(u64::from(x) * u64::from(x));
            let mut term = &one / BigInt::from(x);
            let mut acc = BigInt::zero();
            let mut k: u64 = 0;
            while !term.is_zero() {
                let t = &term / BigInt::from(2 * k + 1);
                if k.is_multiple_of(2) {
                    acc += t;
                } else {
                    acc -= t;
                }
                term = &term / &x2;
                k += 1;
            }
            acc
        };
        let pi_q = atan_inv(5) * 16 - atan_inv(239) * 4;
        Fx { p, pi: pi_q >> g }
    }

    /// `pi` at scale `p`.
    #[must_use]
    pub fn pi(&self) -> &BigInt {
        &self.pi
    }
    fn one(&self) -> BigInt {
        BigInt::one() << self.p
    }
    fn mul(&self, a: &BigInt, b: &BigInt, st: &mut Stats) -> BigInt {
        st.fx_mul += 1;
        (a * b) >> self.p
    }
    fn cmul(&self, a: &Cx, b: &Cx, st: &mut Stats) -> Cx {
        st.fx_mul += 4;
        st.fx_add += 2;
        Cx {
            re: (&a.re * &b.re - &a.im * &b.im) >> self.p,
            im: (&a.re * &b.im + &a.im * &b.re) >> self.p,
        }
    }
    fn cscale(&self, a: &Cx, w: &BigInt, st: &mut Stats) -> Cx {
        st.fx_mul += 2;
        Cx { re: (&a.re * w) >> self.p, im: (&a.im * w) >> self.p }
    }
    /// Floor of a rational at scale `p`.
    #[must_use]
    pub fn from_rat(&self, r: &Q) -> BigInt {
        (r.numer() << self.p).div_floor(r.denom())
    }
    /// `exp(-y)` for `y >= 0` at scale `p`; zero once it is below `2^-(p+8)`.
    pub fn exp_neg(&self, y: &BigInt, st: &mut Stats) -> BigInt {
        if (y >> self.p) >= BigInt::from(self.p + 8) {
            return BigInt::zero();
        }
        let g = 32usize;
        let pe = self.p + g;
        let ye = y << g;
        let half = BigInt::one() << (pe - 1);
        let mut j = 0usize;
        while (&ye >> j) > half {
            j += 1;
        }
        let r = &ye >> j;
        let one = BigInt::one() << pe;
        let mut term = one.clone();
        let mut sum = one;
        let mut n: u64 = 1;
        loop {
            term = ((&term * &r) >> pe) / BigInt::from(n);
            st.fx_mul += 2;
            if term.is_zero() {
                break;
            }
            if n % 2 == 1 {
                sum -= &term;
            } else {
                sum += &term;
            }
            st.fx_add += 1;
            n += 1;
        }
        for _ in 0..j {
            sum = (&sum * &sum) >> pe;
            st.fx_mul += 1;
        }
        sum >> g
    }
    /// `e(t) = exp(2 pi i t)` for rational `t`.
    pub fn cis(&self, t: &Q, st: &mut Stats) -> Cx {
        st.rat_ops += 2;
        let half = qr(1, 2);
        let tr = t - (t + &half).floor();
        let g = 24usize;
        let pe = self.p + g;
        let tf = (tr.numer() << pe).div_floor(tr.denom());
        let theta = ((&tf * (&self.pi << g)) >> pe) * 2;
        let one = BigInt::one() << pe;
        let (mut tre, mut tim) = (one.clone(), BigInt::zero());
        let (mut sre, mut sim) = (one, BigInt::zero());
        let mut n: u64 = 1;
        loop {
            let t1: BigInt = (&tim * &theta) >> pe;
            let nre: BigInt = -(t1 / BigInt::from(n));
            let t2: BigInt = (&tre * &theta) >> pe;
            let nim: BigInt = t2 / BigInt::from(n);
            st.fx_mul += 4;
            tre = nre;
            tim = nim;
            if tre.is_zero() && tim.is_zero() {
                break;
            }
            sre += &tre;
            sim += &tim;
            st.fx_add += 2;
            n += 1;
        }
        Cx { re: sre >> g, im: sim >> g }
    }
    /// Converts a fixed-point value to `f64`.
    #[must_use]
    pub fn to_f64(&self, v: &BigInt) -> f64 {
        fx_to_f64(v, self.p)
    }
}

/// `v / 2^p` as `f64`.
#[must_use]
pub fn fx_to_f64(v: &BigInt, p: usize) -> f64 {
    let shift = p.saturating_sub(64);
    let top = v >> shift;
    top.to_f64().unwrap_or(0.0) * 2f64.powi(-((p - shift) as i32))
}

fn rescale(v: &BigInt, from: usize, to: usize) -> BigInt {
    match from.cmp(&to) {
        Ordering::Equal => v.clone(),
        Ordering::Greater => v >> (from - to),
        Ordering::Less => v << (to - from),
    }
}
fn cx_rescale(c: &Cx, from: usize, to: usize) -> Cx {
    Cx { re: rescale(&c.re, from, to), im: rescale(&c.im, from, to) }
}

// ---------------------------------------------------------------------------
// Rational linear algebra
// ---------------------------------------------------------------------------

fn mat_zero(r: usize, c: usize) -> Mat {
    vec![vec![Q::zero(); c]; r]
}
fn mat_id(n: usize) -> Mat {
    let mut m = mat_zero(n, n);
    for (i, row) in m.iter_mut().enumerate() {
        row[i] = Q::one();
    }
    m
}
fn mat_vec(m: &Mat, v: &[Q]) -> Vec<Q> {
    m.iter()
        .map(|row| row.iter().zip(v).fold(Q::zero(), |a, (x, y)| a + x * y))
        .collect()
}
fn mat_mul(a: &Mat, b: &Mat) -> Mat {
    let (n, k, m) = (a.len(), b.len(), b[0].len());
    let mut c = mat_zero(n, m);
    for i in 0..n {
        for j in 0..m {
            let mut acc = Q::zero();
            for l in 0..k {
                acc += &a[i][l] * &b[l][j];
            }
            c[i][j] = acc;
        }
    }
    c
}
fn mat_t(a: &Mat) -> Mat {
    (0..a[0].len()).map(|j| a.iter().map(|row| row[j].clone()).collect()).collect()
}
fn dot(a: &[Q], b: &[Q]) -> Q {
    a.iter().zip(b).fold(Q::zero(), |s, (x, y)| s + x * y)
}
/// Inverse and determinant by Gauss-Jordan; `None` when singular.
fn mat_inv_det(m: &Mat) -> Option<(Mat, Q)> {
    let n = m.len();
    let mut a: Mat = m.clone();
    let mut inv = mat_id(n);
    let mut det = Q::one();
    for col in 0..n {
        let piv = (col..n).find(|&i| !a[i][col].is_zero())?;
        if piv != col {
            a.swap(piv, col);
            inv.swap(piv, col);
            det = -det;
        }
        let pv = a[col][col].clone();
        det *= &pv;
        for j in 0..n {
            a[col][j] = &a[col][j] / &pv;
            inv[col][j] = &inv[col][j] / &pv;
        }
        for i in 0..n {
            if i != col && !a[i][col].is_zero() {
                let f = a[i][col].clone();
                for j in 0..n {
                    let t1 = &f * &a[col][j];
                    a[i][j] -= t1;
                    let t2 = &f * &inv[col][j];
                    inv[i][j] -= t2;
                }
            }
        }
    }
    Some((inv, det))
}
fn lcm_den(vals: impl Iterator<Item = BigInt>, init: BigInt) -> BigInt {
    vals.fold(init, |a, d| a.lcm(&d))
}

// ---------------------------------------------------------------------------
// LLL on a Gram matrix, and Fincke-Pohst closest vectors
// ---------------------------------------------------------------------------

/// Gram-Schmidt data `(B_i, mu_ij)` from a Gram matrix.
fn gso(h: &Mat, st: &mut Stats) -> (Vec<Q>, Mat) {
    let r = h.len();
    let mut b = vec![Q::zero(); r];
    let mut mu = mat_zero(r, r);
    for i in 0..r {
        for j in 0..i {
            let mut acc = h[i][j].clone();
            for l in 0..j {
                acc -= &mu[j][l] * &mu[i][l] * &b[l];
            }
            mu[i][j] = acc / &b[j];
        }
        let mut acc = h[i][i].clone();
        for l in 0..i {
            acc -= &mu[i][l] * &mu[i][l] * &b[l];
        }
        b[i] = acc;
    }
    st.rat_ops += (r * r * r) as u64;
    (b, mu)
}

fn round_q(x: &Q) -> BigInt {
    (x + qr(1, 2)).floor().to_integer()
}

/// LLL (delta 3/4) of the lattice with Gram matrix `h`. Returns the rows of the
/// unimodular `U` (new basis vector `i` is `sum_j U[i][j] b_j`) and the new Gram.
fn lll_gram(h0: &Mat, st: &mut Stats) -> (Vec<Vec<BigInt>>, Mat) {
    let r = h0.len();
    let mut h = h0.clone();
    let mut u: Vec<Vec<BigInt>> = (0..r)
        .map(|i| (0..r).map(|j| if i == j { BigInt::one() } else { BigInt::zero() }).collect())
        .collect();
    let mut k = 1usize;
    let mut guard = 0u64;
    while k < r {
        guard += 1;
        assert!(guard < 5_000_000, "LLL did not terminate");
        let (b, mut mu) = gso(&h, st);
        for j in (0..k).rev() {
            let qj = round_q(&mu[k][j]);
            if !qj.is_zero() {
                let qq = qz(&qj);
                for l in 0..r {
                    let t = &qj * &u[j][l];
                    u[k][l] -= t;
                }
                // h: b_k -= q b_j
                let hjj = h[j][j].clone();
                let hkj = h[k][j].clone();
                let hkk = h[k][k].clone();
                for l in 0..r {
                    if l != k {
                        let nv = &h[k][l] - &qq * &h[j][l];
                        h[k][l] = nv.clone();
                        h[l][k] = nv;
                    }
                }
                h[k][k] = hkk - &qq * &hkj * qi(2) + &qq * &qq * hjj;
                for l in 0..j {
                    let t = &qq * &mu[j][l];
                    mu[k][l] -= t;
                }
                mu[k][j] -= qq;
                st.rat_ops += (4 * r) as u64;
            }
        }
        let lhs = b[k].clone();
        let rhs = (qr(3, 4) - &mu[k][k - 1] * &mu[k][k - 1]) * &b[k - 1];
        if lhs >= rhs {
            k += 1;
        } else {
            u.swap(k, k - 1);
            h.swap(k, k - 1);
            for row in h.iter_mut() {
                row.swap(k, k - 1);
            }
            k = (k - 1).max(1);
        }
    }
    (u, h)
}

struct Cvp<'a> {
    r: usize,
    bb: &'a [Q],
    mu: &'a Mat,
}

impl Cvp<'_> {
    /// All points of minimal `|n - n0|_H^2` over integer `n` (as `y = n - n0`).
    fn closest(&self, n0: &[Q], st: &mut Stats) -> (Q, Vec<Vec<Q>>) {
        let mut best: Option<Q> = None;
        let mut out: Vec<Vec<Q>> = Vec::new();
        let mut y = vec![Q::zero(); self.r];
        self.dfs(self.r, &mut y, n0, &Q::zero(), &mut best, &mut out, st);
        (best.expect("nonempty"), out)
    }

    #[allow(clippy::too_many_arguments)]
    fn dfs(
        &self,
        level: usize,
        y: &mut Vec<Q>,
        n0: &[Q],
        partial: &Q,
        best: &mut Option<Q>,
        out: &mut Vec<Vec<Q>>,
        st: &mut Stats,
    ) {
        let i = level - 1;
        let mut t = n0[i].clone();
        for j in (i + 1)..self.r {
            t -= &self.mu[j][i] * &y[j];
        }
        st.rat_ops += (self.r - i) as u64;
        let lo0 = t.floor().to_integer();
        let mut lo = lo0.clone();
        let mut hi = lo0 + 1;
        loop {
            let dl = &t - qz(&lo);
            let dh = qz(&hi) - &t;
            let (n, d) = if dl <= dh {
                let n = lo.clone();
                lo -= 1;
                (n, dl)
            } else {
                let n = hi.clone();
                hi += 1;
                (n, dh)
            };
            let c = partial + &self.bb[i] * &d * &d;
            st.cvp_nodes += 1;
            st.rat_ops += 6;
            if let Some(b) = best.as_ref() {
                if c > *b {
                    break;
                }
            }
            y[i] = qz(&n) - &n0[i];
            if i == 0 {
                match best.as_ref().map(|b| c.cmp(b)) {
                    None | Some(Ordering::Less) => {
                        *best = Some(c);
                        out.clear();
                        out.push(y.clone());
                    }
                    Some(Ordering::Equal) => out.push(y.clone()),
                    Some(Ordering::Greater) => {}
                }
            } else {
                self.dfs(i, y, n0, &c, best, out, st);
            }
        }
    }
}

// ---------------------------------------------------------------------------
// Quadratic data and one recursion level
// ---------------------------------------------------------------------------

/// Instance of Theorem A.1: `sum_z exp(-pi |z-a|_A^2) e(z^T C z + beta.z + gamma)`.
#[derive(Clone, Debug)]
pub struct Instance {
    /// Number of variables.
    pub s: usize,
    /// Positive definite `A` (symmetric).
    pub a0: Mat,
    /// Center `a`.
    pub a: Vec<Q>,
    /// Quadratic part `C` of the phase (symmetric).
    pub c: Mat,
    /// Linear part of the phase.
    pub beta: Vec<Q>,
    /// Constant of the phase.
    pub gamma: Q,
}

struct Node {
    amat: Mat,
    a: Vec<Q>,
    c: Mat,
    beta: Vec<Q>,
    gamma: Q,
}

struct Child {
    a: Vec<Q>,
    beta: Vec<Q>,
    gamma: Q,
}

/// Lattice data shared by all linear-phase calls of one recursion level.
struct Level {
    r: usize,
    binv_det_sqrt_den: Q, // det(B)
    f: Mat,
    finv: Mat,
    u: Vec<Vec<BigInt>>,
    uinvt: Mat,
    bb: Vec<Q>,
    mu: Mat,
    g0: BigInt,
    q0f: BigInt,
}

fn build_level(node: &Node, st: &mut Stats) -> Level {
    let s = node.a.len();
    let r = 2 * s;
    let b: Mat = node.amat.iter().map(|row| row.iter().map(|x| x * qi(2)).collect()).collect();
    let (binv, detb) = mat_inv_det(&b).expect("B nonsingular");
    let d: Mat = node.c.iter().map(|row| row.iter().map(|x| x * qi(4)).collect()).collect();
    let mut f = mat_id(r);
    let mut finv = mat_id(r);
    for i in 0..s {
        for j in 0..s {
            f[s + i][j] = -&d[i][j];
            finv[s + i][j] = d[i][j].clone();
        }
    }
    let mut g = mat_zero(r, r);
    for i in 0..s {
        for j in 0..s {
            g[i][j] = b[i][j].clone();
            g[s + i][s + j] = binv[i][j].clone();
        }
    }
    let h0 = mat_mul(&mat_mul(&mat_t(&f), &g), &f);
    let (u, h) = lll_gram(&h0, st);
    let (bb, mu) = gso(&h, st);
    let um: Mat = u.iter().map(|row| row.iter().map(qz).collect()).collect();
    let (uinv, _) = mat_inv_det(&um).expect("unimodular");
    let uinvt = mat_t(&uinv);
    let g0 = lcm_den(g.iter().flatten().map(|x| x.denom().clone()), BigInt::one());
    let q0f = lcm_den(f.iter().flatten().map(|x| (x / qi(2)).denom().clone()), BigInt::one());
    Level { r, binv_det_sqrt_den: detb, f, finv, u, uinvt, bb, mu, g0, q0f }
}

fn ceil_log2(n: &BigInt) -> usize {
    // smallest e with 2^e >= n (n >= 1)
    let m: BigInt = n - 1;
    if m.is_zero() {
        0
    } else {
        m.bits() as usize
    }
}

/// Parameters of one linear-phase call: working precision and doubling depth.
#[derive(Clone, Copy, Debug)]
pub struct CallParams {
    /// Doubling levels `J`.
    pub j: usize,
    /// Working fractional bits.
    pub p: usize,
}

fn call_params(lv: &Level, c: &[Q], p_target: usize, guard_extra: usize) -> CallParams {
    let r = lv.r;
    let q0 = lcm_den(c.iter().map(|x| x.denom().clone()), lv.q0f.clone());
    let rr: BigInt = &lv.g0 * &q0 * &q0;
    // 2^u > 2^r r! (1+R)^(r+1)
    let mut fact = BigInt::one();
    for i in 2..=r {
        fact *= i;
    }
    let ubound: BigInt = (BigInt::one() << r) * fact * (&rr + BigInt::one()).pow((r + 1) as u32);
    let u = ubound.bits() as usize;
    let mut p = p_target + 32;
    let mut j = 6usize;
    for _ in 0..4 {
        let need: BigInt = BigInt::one() + &rr * BigInt::from(p + u + 16);
        j = ceil_log2(&need).max(6);
        p = p_target + 32 + guard_extra + j * (r + 2) / 2;
    }
    CallParams { j, p }
}

/// Section A.1 doubling for `T(G, F, c, xi)`; returns the value at scale `cp.p`.
fn t_call(lv: &Level, c: &[Q], xi: &[Q], cp: CallParams, st: &mut Stats) -> Cx {
    st.tcalls += 1;
    let r = lv.r;
    let nt = 1usize << r;
    let p = cp.p;
    let fx = Fx::new(p);
    let fic = mat_vec(&lv.finv, c);
    let xif: Vec<Q> = (0..r).map(|j| (0..r).fold(Q::zero(), |a, i| a + &lv.f[i][j] * &xi[i])).collect();
    let cvp = Cvp { r, bb: &lv.bb, mu: &lv.mu };

    let mut dtab: Vec<Q> = Vec::with_capacity(2 * nt);
    let mut mtab: Vec<BigInt> = Vec::with_capacity(2 * nt);
    let mut ztab: Vec<Cx> = Vec::with_capacity(2 * nt);
    for hf in 0..2usize {
        for a in 0..nt {
            let n0_old: Vec<Q> = (0..r)
                .map(|j| {
                    let mut v = -qr(((a >> j) & 1) as i64, 2);
                    if hf == 1 {
                        v -= &fic[j];
                    }
                    v
                })
                .collect();
            let n0p = mat_vec(&lv.uinvt, &n0_old);
            st.rat_ops += (r * r) as u64;
            let (d, ys) = cvp.closest(&n0p, st);
            let mut zsum = Cx::zero();
            for yp in &ys {
                // y_old = U^T y'
                let mut ph = Q::zero();
                for j in 0..r {
                    let mut yo = Q::zero();
                    for i in 0..r {
                        yo += qz(&lv.u[i][j]) * &yp[i];
                    }
                    ph += &xif[j] * yo;
                }
                st.rat_ops += (r * r + r) as u64;
                zsum = zsum.add(&fx.cis(&ph, st));
            }
            dtab.push(d);
            mtab.push(BigInt::from(ys.len()) << p);
            ztab.push(zsum);
        }
    }
    // excess table e(hf,a,b) = d(hf,a^b) + d(0,b) - d(hf,a), as exact rationals and f64
    let mut ef: Vec<f64> = Vec::with_capacity(2 * nt * nt);
    for hf in 0..2usize {
        for a in 0..nt {
            for b in 0..nt {
                let e = &dtab[hf * nt + (a ^ b)] + &dtab[b] - &dtab[hf * nt + a];
                st.rat_ops += 2;
                debug_assert!(!e.is_negative());
                ef.push(e.to_f64().unwrap_or(f64::MAX));
            }
        }
    }
    let two_pi = 2.0 * std::f64::consts::PI;
    let thresh = 0.6932 * (p as f64 + 8.0);
    for jj in (0..cp.j).rev() {
        let tau = 2f64.powi(jj as i32);
        let mut nm: Vec<BigInt> = Vec::with_capacity(2 * nt);
        let mut nz: Vec<Cx> = Vec::with_capacity(2 * nt);
        for hf in 0..2usize {
            for a in 0..nt {
                let mut sm = BigInt::zero();
                let mut sz = Cx::zero();
                for b in 0..nt {
                    let efv = ef[(hf * nt + a) * nt + b];
                    if two_pi * tau * efv > thresh {
                        continue;
                    }
                    let e = &dtab[hf * nt + (a ^ b)] + &dtab[b] - &dtab[hf * nt + a];
                    let w = if e.is_zero() {
                        fx.one()
                    } else {
                        let y = fx.from_rat(&(e * Q::from_integer(BigInt::from(2) << jj)));
                        let ypi = fx.mul(&y, fx.pi(), st);
                        fx.exp_neg(&ypi, st)
                    };
                    st.dbl_terms += 1;
                    if w.is_zero() {
                        continue;
                    }
                    let m1 = &mtab[hf * nt + (a ^ b)];
                    let m2 = &mtab[b];
                    let wm = fx.mul(&w, m1, st);
                    sm += fx.mul(&wm, m2, st);
                    let zz = fx.cmul(&ztab[hf * nt + (a ^ b)], &ztab[b], st);
                    sz = sz.add(&fx.cscale(&zz, &w, st));
                    st.fx_add += 3;
                }
                let mut mnew = (&sm << p).sqrt();
                st.fx_mul += 1;
                let one = fx.one();
                if mnew < one {
                    mnew = one;
                }
                let zre = (&sz.re << p).div_floor(&mnew);
                let zim = (&sz.im << p).div_floor(&mnew);
                st.fx_mul += 2;
                nm.push(mnew);
                nz.push(Cx { re: zre, im: zim });
            }
        }
        mtab = nm;
        ztab = nz;
    }
    // e^{-pi d_{c,0}} Z_1(c, 0)
    let dpi = fx.mul(&fx.from_rat(&dtab[nt]), fx.pi(), st);
    let pref = fx.exp_neg(&dpi, st);
    fx.cscale(&ztab[nt], &pref, st)
}

// ---------------------------------------------------------------------------
// The recursion of Section A.4
// ---------------------------------------------------------------------------

/// Result of one evaluation.
#[derive(Clone, Debug)]
pub struct Evaluation {
    /// Value at scale `2^-scale`.
    pub value: Cx,
    /// Fractional bits of `value`.
    pub scale: usize,
    /// Operation counters.
    pub stats: Stats,
    /// Recursion depth at which the stopping rule fired.
    pub depth: usize,
    /// Target precision bits `P`.
    pub p_target: usize,
}

fn norm_inf_inv(a: &Mat) -> Q {
    let (inv, _) = mat_inv_det(a).expect("A invertible");
    inv.iter()
        .map(|row| row.iter().fold(Q::zero(), |s, x| s + x.abs()))
        .max()
        .unwrap()
}

/// Least `h >= 0` with `2^h >= |A_0^{-1}|_inf`.
fn h_of(a0: &Mat) -> usize {
    let n = norm_inf_inv(a0);
    let mut h = 0usize;
    while qi(1 << h.min(62)) < n {
        h += 1;
    }
    h
}

fn stops(k: usize, h: usize, s: usize, m: usize) -> bool {
    if 2 * k < h {
        return false;
    }
    let lhs = BigInt::one() << (2 * k - h);
    let rhs = BigInt::from(64u32) * BigInt::from((s + m + 1) * (s + m + 1));
    lhs >= rhs
}

fn eval_q(c: &Mat, beta: &[Q], gamma: &Q, z: &[Q]) -> Q {
    let cz = mat_vec(c, z);
    dot(z, &cz) + dot(beta, z) + gamma
}

struct Ctx {
    s: usize,
    p_target: usize,
    h: usize,
    sc: usize,
    guard_extra: usize,
}

impl Ctx {
    fn m_at(&self, k: usize) -> usize {
        self.p_target + (self.s + 6) * k
    }

    fn leaf(&self, node: &Node, st: &mut Stats) -> Cx {
        let fx = Fx::new(self.sc);
        let zs: Vec<Q> = node.a.iter().map(|x| qz(&round_q(x))).collect();
        let diff: Vec<Q> = zs.iter().zip(&node.a).map(|(z, a)| z - a).collect();
        let ad = mat_vec(&node.amat, &diff);
        let qf = dot(&diff, &ad);
        let y = fx.mul(&fx.from_rat(&qf), fx.pi(), st);
        let w = fx.exp_neg(&y, st);
        let ph = fx.cis(&eval_q(&node.c, &node.beta, &node.gamma, &zs), st);
        fx.cscale(&ph, &w, st)
    }

    fn children(&self, node: &Node) -> Vec<Child> {
        let s = self.s;
        (0..(1usize << s))
            .map(|e| {
                let ev: Vec<Q> = (0..s).map(|i| qi(((e >> i) & 1) as i64)).collect();
                let a: Vec<Q> = node.a.iter().zip(&ev).map(|(x, y)| (x - y) / qi(2)).collect();
                let cev = mat_vec(&node.c, &ev);
                let beta: Vec<Q> = (0..s).map(|i| &cev[i] * qi(4) + &node.beta[i] * qi(2)).collect();
                let gamma = eval_q(&node.c, &node.beta, &node.gamma, &ev);
                Child { a, beta, gamma }
            })
            .collect()
    }

    /// Gram entries `S_e conj(S_h)` for the listed pairs, at scale `sc`.
    fn grams(&self, lv: &Level, ch: &[Child], pairs: &[(usize, usize)], m: usize, st: &mut Stats) -> Vec<Cx> {
        let s = self.s;
        let j0 = 1usize << s;
        let pg = 2 * m + 2 * s + 10;
        let tasks: Vec<(usize, usize)> = (0..pairs.len()).flat_map(|i| (0..j0).map(move |rho| (i, rho))).collect();
        let sc = self.sc;
        let ge = self.guard_extra;
        let results: Vec<(Cx, Stats)> = tasks
            .par_iter()
            .map(|&(pi, rho)| {
                let (e, h) = pairs[pi];
                let mut lst = Stats::default();
                let rho_v: Vec<Q> = (0..s).map(|i| qi(((rho >> i) & 1) as i64)).collect();
                let ap: Vec<Q> = (0..s).map(|i| &ch[e].a[i] + &ch[h].a[i]).collect();
                let bp: Vec<Q> = (0..s).map(|i| &ch[e].a[i] - &ch[h].a[i]).collect();
                let f: Vec<Q> = (0..s).map(|i| (&ch[e].beta[i] - &ch[h].beta[i] + &rho_v[i]) / qi(2)).collect();
                let g: Vec<Q> = (0..s).map(|i| (&ch[e].beta[i] + &ch[h].beta[i] - &rho_v[i]) / qi(2)).collect();
                let cprime = &ch[e].gamma - &ch[h].gamma;
                let mut cvec: Vec<Q> = ap.iter().map(|x| -x.clone()).collect();
                cvec.extend(g.iter().map(|x| -x.clone()));
                let mut xi: Vec<Q> = f.clone();
                xi.extend(bp.iter().map(|x| -x.clone()));
                let cp = call_params(lv, &cvec, pg + 8, ge);
                let t = t_call(lv, &cvec, &xi, cp, &mut lst);
                let fx = Fx::new(cp.p);
                let ph = &cprime + dot(&f, &ap);
                let phase = fx.cis(&ph, &mut lst);
                // det(B)^(-1/2) at scale p
                let dn = lv.binv_det_sqrt_den.clone();
                let isq = ((BigInt::one() << (2 * cp.p)) * dn.denom() / dn.numer()).sqrt();
                lst.fx_mul += 2;
                let d0 = fx.cscale(&phase, &isq, &mut lst);
                let val = fx.cmul(&d0, &t, &mut lst);
                (cx_rescale(&val, cp.p, sc), lst)
            })
            .collect();
        let mut out = vec![Cx::zero(); pairs.len()];
        for (idx, (v, lst)) in results.into_iter().enumerate() {
            let pi = tasks[idx].0;
            out[pi] = out[pi].add(&v);
            st.add(&lst);
        }
        // average over rho
        for v in &mut out {
            v.re = &v.re >> s;
            v.im = &v.im >> s;
        }
        out
    }

    fn rec(&self, node: &Node, k: usize, st: &mut Stats) -> (Cx, usize) {
        let s = self.s;
        let m = self.m_at(k);
        if stops(k, self.h, s, m) {
            return (self.leaf(node, st), k);
        }
        st.levels += 1;
        let lv = build_level(node, st);
        let ch = self.children(node);
        let j0 = 1usize << s;
        // diagonal entries
        let diag_pairs: Vec<(usize, usize)> = (0..j0).map(|e| (e, e)).collect();
        let diag = self.grams(&lv, &ch, &diag_pairs, m, st);
        let mut star = 0usize;
        for e in 1..j0 {
            if diag[e].re > diag[star].re {
                star = e;
            }
        }
        // threshold 4 tau^2 = 2^-(2m+2s+6)
        let thr = BigInt::one() << (self.sc - (2 * m + 2 * s + 6));
        if diag[star].re <= thr {
            return (Cx::zero(), k + 1);
        }
        let col_pairs: Vec<(usize, usize)> = (0..j0).filter(|&e| e != star).map(|e| (e, star)).collect();
        let col = self.grams(&lv, &ch, &col_pairs, m, st);
        let mut sum = diag[star].clone();
        for c in &col {
            sum = sum.add(c);
        }
        // child star
        let cs = &ch[star];
        let child = Node {
            amat: node.amat.iter().map(|row| row.iter().map(|x| x * qi(4)).collect()).collect(),
            a: cs.a.clone(),
            c: node.c.iter().map(|row| row.iter().map(|x| x * qi(4)).collect()).collect(),
            beta: cs.beta.clone(),
            gamma: cs.gamma.clone(),
        };
        let (sstar, depth) = self.rec(&child, k + 1, st);
        // S ~ sum / conj(S*)
        let w = sstar.conj();
        let sc = self.sc;
        let dn = &w.re * &w.re + &w.im * &w.im;
        st.fx_mul += 6;
        if dn.is_zero() {
            return (Cx::zero(), depth);
        }
        let nr = &sum.re * &w.re + &sum.im * &w.im;
        let ni = &sum.im * &w.re - &sum.re * &w.im;
        let re = (nr << sc).div_floor(&dn);
        let im = (ni << sc).div_floor(&dn);
        (Cx { re, im }, depth)
    }
}

/// Evaluates the instance to absolute error about `2^-p_target`.
///
/// `guard_extra` adds working bits to every linear-phase call (0 is the default
/// used by the runner; tests raise it to check precision sufficiency).
#[must_use]
pub fn evaluate(inst: &Instance, p_target: usize, guard_extra: usize) -> Evaluation {
    let s = inst.s;
    let h = h_of(&inst.a0);
    let mut kmax = 0usize;
    while !stops(kmax, h, s, p_target + (s + 6) * kmax) {
        kmax += 1;
    }
    let m_last = p_target + (s + 6) * kmax;
    let sc = 2 * m_last + 2 * s + 10 + 48;
    let ctx = Ctx { s, p_target, h, sc, guard_extra };
    let node = Node {
        amat: inst.a0.clone(),
        a: inst.a.clone(),
        c: inst.c.clone(),
        beta: inst.beta.clone(),
        gamma: inst.gamma.clone(),
    };
    let mut st = Stats::default();
    let (value, depth) = ctx.rec(&node, 0, &mut st);
    Evaluation { value, scale: sc, stats: st, depth, p_target }
}

/// Direct enumeration of the same sum in `f64`: returns `(re, im, points)`.
///
/// The box per coordinate is `|z_i - a_i| <= sqrt(88 ln2 / pi * (A^{-1})_{ii})`,
/// which bounds the omitted Gaussian mass below `2^-88`.
#[must_use]
pub fn direct_sum(inst: &Instance) -> (f64, f64, u64) {
    let s = inst.s;
    let (inv, _) = mat_inv_det(&inst.a0).expect("A invertible");
    let mut lo = vec![0i64; s];
    let mut hi = vec![0i64; s];
    for i in 0..s {
        let aii = inv[i][i].to_f64().unwrap();
        let w = (88.0 * std::f64::consts::LN_2 / std::f64::consts::PI * aii).sqrt();
        let ai = inst.a[i].to_f64().unwrap();
        lo[i] = (ai - w).floor() as i64;
        hi[i] = (ai + w).ceil() as i64;
    }
    let a0f: Vec<Vec<f64>> = inst.a0.iter().map(|r| r.iter().map(|x| x.to_f64().unwrap()).collect()).collect();
    let af: Vec<f64> = inst.a.iter().map(|x| x.to_f64().unwrap()).collect();
    let mut z = lo.clone();
    let (mut re, mut im, mut cnt) = (0.0f64, 0.0f64, 0u64);
    loop {
        let zq: Vec<Q> = z.iter().map(|&v| qi(v)).collect();
        let d: Vec<f64> = (0..s).map(|i| z[i] as f64 - af[i]).collect();
        let mut qf = 0.0;
        for i in 0..s {
            for j in 0..s {
                qf += d[i] * a0f[i][j] * d[j];
            }
        }
        let w = (-std::f64::consts::PI * qf).exp();
        if w > 0.0 {
            let ph = eval_q(&inst.c, &inst.beta, &inst.gamma, &zq);
            let frac = (&ph - ph.floor()).to_f64().unwrap();
            let ang = 2.0 * std::f64::consts::PI * frac;
            re += w * ang.cos();
            im += w * ang.sin();
        }
        cnt += 1;
        let mut i = 0;
        loop {
            if i == s {
                return (re, im, cnt);
            }
            z[i] += 1;
            if z[i] > hi[i] {
                z[i] = lo[i];
                i += 1;
            } else {
                break;
            }
        }
    }
}

/// `(re, im)` of an evaluation as `f64`.
#[must_use]
pub fn eval_f64(ev: &Evaluation) -> (f64, f64) {
    (fx_to_f64(&ev.value.re, ev.scale), fx_to_f64(&ev.value.im, ev.scale))
}

// ---------------------------------------------------------------------------
// Seeds (docs/experiment-seeds.md, policy isogeny-labs/experiment-seeds/v1)
// ---------------------------------------------------------------------------

/// Study identifier used in every derivation.
pub const STUDY: &str = "zhang-zs5-gaussian-sum";

/// 128-bit master seed: the first 16 bytes of
/// `BLAKE3("isogeny-labs/experiment-seeds/v1|zhang-zs5-gaussian-sum|master|2026-12-21")`.
#[must_use]
pub fn master_seed() -> [u8; 16] {
    let h = blake3::hash(format!("isogeny-labs/experiment-seeds/v1|{STUDY}|master|2026-12-21").as_bytes());
    let mut out = [0u8; 16];
    out.copy_from_slice(&h.as_bytes()[..16]);
    out
}

/// Stream seed: first 8 bytes (little endian) of
/// `BLAKE3(master || "|" || role || "|" || cell || "|" || replicate)`.
#[must_use]
pub fn stream_seed(master: &[u8; 16], role: &str, cell: &str, replicate: u32) -> u64 {
    let mut hasher = blake3::Hasher::new();
    hasher.update(master);
    hasher.update(format!("|{role}|{cell}|{replicate}").as_bytes());
    let d = hasher.finalize();
    u64::from_le_bytes(d.as_bytes()[..8].try_into().unwrap())
}

/// `splitmix64` stream.
pub struct Stream(u64);

impl Stream {
    /// Next word.
    pub fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
    /// Uniform integer in `[lo, hi]`.
    pub fn range(&mut self, lo: i64, hi: i64) -> i64 {
        lo + (self.next_u64() % ((hi - lo + 1) as u64)) as i64
    }
}

/// Cell identifier of an Appendix-A cell.
#[must_use]
pub fn a_cell_id(s: usize, eps_exp: u32) -> String {
    format!("A:s={s}:eps=2^-{eps_exp}")
}

/// Random instance of the frozen design: `A_0 = eps (I + diag(k_i/8) + offdiag(+-k/16))`,
/// `C` symmetric with entries `k/16`, `beta_i = k/16`, `gamma = k/16`, `a_i = k/16`.
#[must_use]
pub fn gen_instance(master: &[u8; 16], s: usize, eps_exp: u32, rep: u32) -> Instance {
    let cell = a_cell_id(s, eps_exp);
    let mk = |role: &str| Stream(stream_seed(master, role, &cell, rep));
    let eps = qr(1, 1i64 << eps_exp);
    let mut sa = mk("form_A");
    let mut a0 = mat_zero(s, s);
    for i in 0..s {
        for j in i..s {
            let v = if i == j {
                &eps * (Q::one() + qr(sa.range(0, 3), 8))
            } else {
                &eps * qr(sa.range(-1, 1), 16)
            };
            a0[i][j] = v.clone();
            a0[j][i] = v;
        }
    }
    let mut sc = mk("phase_C");
    let mut c = mat_zero(s, s);
    for i in 0..s {
        for j in i..s {
            let v = qr(sc.range(-8, 8), 16);
            c[i][j] = v.clone();
            c[j][i] = v;
        }
    }
    let mut sb = mk("phase_beta");
    let beta: Vec<Q> = (0..s).map(|_| qr(sb.range(-16, 16), 16)).collect();
    let mut sg = mk("phase_gamma");
    let gamma = qr(sg.range(0, 15), 16);
    let mut sca = mk("center_a");
    let a: Vec<Q> = (0..s).map(|_| qr(sca.range(0, 15), 16)).collect();
    Instance { s, a0, a, c, beta, gamma }
}

// ---------------------------------------------------------------------------
// Lemma 9.2 schedule
// ---------------------------------------------------------------------------

fn iroot_ceil(n: &BigUint, k: u32) -> BigUint {
    // smallest a with a^k >= n
    let mut lo = BigUint::zero();
    let mut hi = BigUint::one();
    while hi.pow(k) < *n {
        hi <<= 1;
    }
    while lo < hi {
        let mid: BigUint = (&lo + &hi) >> 1;
        if mid.pow(k) >= *n {
            hi = mid;
        } else {
            lo = mid + 1u32;
        }
    }
    lo
}

fn log2_big(n: &BigUint) -> f64 {
    let b = n.bits();
    if b <= 60 {
        (n.to_f64().unwrap()).log2()
    } else {
        let top = (n >> (b - 60)).to_f64().unwrap();
        top.log2() + (b - 60) as f64
    }
}

/// One reduction step of Lemma 9.2.
#[derive(Clone, Debug)]
pub struct BoxStep {
    /// `W_j` at the start of the step.
    pub w: BigUint,
    /// Least even `A >= W^{1/5}`.
    pub a: BigUint,
    /// `T = A^2 + 1`.
    pub t: BigUint,
    /// `H_T = floor(m (4T)^2 / 12)`.
    pub ht: BigUint,
}

/// Schedule and counts of the box reduction.
#[derive(Clone, Debug)]
pub struct BoxSchedule {
    /// Box variables.
    pub m: u32,
    /// `log2(2 B0)`.
    pub log2_2b0: u32,
    /// Number of steps `l`.
    pub l: u32,
    /// Steps.
    pub steps: Vec<BoxStep>,
    /// `W_l`.
    pub w_l: BigUint,
    /// `log2 N_p`, `N_p = (2 3^l ceil(24 (1 + W_l)))^m`.
    pub log2_np_bound: f64,
    /// `log2` of the enumerated path count `2^m 3^{ml} #u`.
    pub log2_paths: f64,
    /// Whether `#u` was counted exactly (`m <= 3`) or by the orthant-ball volume.
    pub u_exact: bool,
    /// `log2 #u`.
    pub log2_u: f64,
    /// `log2` of the number of frequencies per path (product of periods).
    pub log2_freq: f64,
    /// Variables of the unrestricted routine (`s = 0`): `m + 2 m l`.
    pub vars: u32,
    /// Constraints per path `h = 2l + 2`.
    pub h: u32,
}

/// Number of `u in Z_{>=0}^m` with `|u|^2 <= n` for `m = 1, 2, 3` (exact).
fn count_orthant(m: u32, n: u64) -> u64 {
    fn isqrt(n: u64) -> u64 {
        let mut x = (n as f64).sqrt() as u64;
        while x * x > n {
            x -= 1;
        }
        while (x + 1) * (x + 1) <= n {
            x += 1;
        }
        x
    }
    fn c2(n: u64) -> u64 {
        (0..=isqrt(n)).map(|a| isqrt(n - a * a) + 1).sum()
    }
    match m {
        1 => isqrt(n) + 1,
        2 => c2(n),
        3 => (0..=isqrt(n)).into_par_iter().map(|a| c2(n - a * a)).sum(),
        _ => unreachable!(),
    }
}

fn ln_gamma_half(m: u32) -> f64 {
    // ln Gamma(m/2 + 1)
    if m.is_multiple_of(2) {
        (1..=(m / 2)).map(|i| f64::from(i).ln()).sum()
    } else {
        // Gamma(k + 1/2) with m = 2k - 1 ... Gamma(m/2+1) = (m/2) (m/2-2)... sqrt(pi)/2^((m+1)/2) * m!!
        let mut v = std::f64::consts::PI.sqrt().ln();
        let mut x = f64::from(m) / 2.0;
        while x > 0.0 {
            v += x.ln();
            x -= 1.0;
        }
        v
    }
}

/// Builds the schedule of Lemma 9.2 for `m` box variables and `log2(2 B0)`.
#[must_use]
pub fn box_schedule(m: u32, log2_2b0: u32) -> BoxSchedule {
    let big_l = log2_2b0; // ceil(log2(2 B0)) for a power of two
    let mut l = 0u32;
    while BigUint::from(3u32).pow(l) * BigUint::from(big_l) > BigUint::from(5u32).pow(l) {
        l += 1;
    }
    let mut w = BigUint::one() << log2_2b0;
    let mut steps = Vec::new();
    let forty5 = BigUint::from(40u32).pow(5);
    for _ in 0..l {
        let mut a = iroot_ceil(&w, 5);
        if a.is_odd() {
            a += 1u32;
        }
        let t = &a * &a + 1u32;
        let ht = (BigUint::from(4u32) * BigUint::from(m) * &t * &t) / 3u32;
        steps.push(BoxStep { w: w.clone(), a, t, ht });
        // W' = ceil(40 W^{3/5}): least w' with w'^5 >= 40^5 W^3
        let target = &forty5 * &w * &w * &w;
        w = iroot_ceil(&target, 5);
    }
    let w_l = w;
    let np = (BigUint::from(2u32) * BigUint::from(3u32).pow(l) * (BigUint::from(24u32) * (&w_l + 1u32))).pow(m);
    let n_u: BigUint = BigUint::from(m) * &w_l * &w_l;
    let (log2_u, u_exact) = if m <= 3 {
        let nn = n_u.to_u64().expect("fits");
        ((count_orthant(m, nn) as f64).log2(), true)
    } else {
        let rho2 = n_u.to_f64().unwrap();
        let ln_v = f64::from(m) / 2.0 * std::f64::consts::PI.ln() + f64::from(m) / 2.0 * rho2.ln()
            - ln_gamma_half(m)
            - f64::from(m) * std::f64::consts::LN_2;
        (ln_v / std::f64::consts::LN_2, false)
    };
    let log2_paths = f64::from(m) + f64::from(m * l) * 3f64.log2() + log2_u;
    let h = 2 * l + 2;
    let b0 = (BigUint::one() << log2_2b0) >> 1;
    let first = log2_big(&(BigUint::from(m) * &b0 * &b0 + 1u32));
    let mut lf = (8.0 * f64::from(h)).log2() + first; // first
    lf += (8.0 * f64::from(h)).log2(); // last
    for st in &steps {
        let l1 = log2_big(&(&st.ht + 1u32));
        let l2 = log2_big(&(&st.t * &st.ht + 1u32));
        lf += (8.0 * f64::from(h)).log2() + l1 + (8.0 * f64::from(h)).log2() + l2;
    }
    BoxSchedule {
        m,
        log2_2b0,
        l,
        steps,
        w_l,
        log2_np_bound: log2_big(&np),
        log2_paths,
        u_exact,
        log2_u,
        log2_freq: lf,
        vars: m + 2 * m * l,
        h,
    }
}

// ---------------------------------------------------------------------------
// Least squares with an interval
// ---------------------------------------------------------------------------

/// Two-sided 95% Student `t` quantile for `df` degrees of freedom.
#[must_use]
pub fn t95(df: usize) -> f64 {
    const T: [f64; 30] = [
        12.706, 4.303, 3.182, 2.776, 2.571, 2.447, 2.365, 2.306, 2.262, 2.228, 2.201, 2.179, 2.160, 2.145, 2.131, 2.120,
        2.110, 2.101, 2.093, 2.086, 2.080, 2.074, 2.069, 2.064, 2.060, 2.056, 2.052, 2.048, 2.045, 2.042,
    ];
    if df == 0 {
        f64::INFINITY
    } else if df <= 30 {
        T[df - 1]
    } else {
        1.96
    }
}

/// OLS `y = alpha + c x`: `(alpha, c, c_half_width95, n)`.
#[must_use]
pub fn fit_line(xs: &[f64], ys: &[f64]) -> (f64, f64, f64, usize) {
    let n = xs.len();
    let nf = n as f64;
    let mx = xs.iter().sum::<f64>() / nf;
    let my = ys.iter().sum::<f64>() / nf;
    let sxx: f64 = xs.iter().map(|x| (x - mx) * (x - mx)).sum();
    let sxy: f64 = xs.iter().zip(ys).map(|(x, y)| (x - mx) * (y - my)).sum();
    let c = sxy / sxx;
    let alpha = my - c * mx;
    let rss: f64 = xs.iter().zip(ys).map(|(x, y)| (y - alpha - c * x).powi(2)).sum();
    let df = n.saturating_sub(2);
    let se = if df > 0 { (rss / df as f64 / sxx).sqrt() } else { f64::NAN };
    (alpha, c, t95(df) * se, n)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fixed_point_primitives() {
        let fx = Fx::new(128);
        let mut st = Stats::default();
        let pi = fx.to_f64(fx.pi());
        assert!((pi - std::f64::consts::PI).abs() < 1e-15);
        let one = fx.from_rat(&qi(1));
        let e1 = fx.to_f64(&fx.exp_neg(&one, &mut st));
        assert!((e1 - (-1f64).exp()).abs() < 1e-15);
        let big = fx.from_rat(&qi(500));
        assert!(fx.exp_neg(&big, &mut st).is_zero());
        let c = fx.cis(&qr(1, 4), &mut st);
        assert!(fx.to_f64(&c.re).abs() < 1e-15 && (fx.to_f64(&c.im) - 1.0).abs() < 1e-15);
        let c = fx.cis(&qr(7, 3), &mut st); // = e(1/3)
        let ang = 2.0 * std::f64::consts::PI / 3.0;
        assert!((fx.to_f64(&c.re) - ang.cos()).abs() < 1e-15);
        assert!((fx.to_f64(&c.im) - ang.sin()).abs() < 1e-15);
        // high-precision agreement: pi digits 3.14159265358979323846264338327950288...
        let top = (fx.pi() >> 100usize).to_u64().unwrap();
        assert_eq!(top, (std::f64::consts::PI * 2f64.powi(28)) as u64);
    }

    #[test]
    fn lll_and_cvp_two_dim() {
        // Z^2 with a skewed basis: Gram of columns (1,0), (1000, 1)
        let h: Mat = vec![vec![qi(1), qi(1000)], vec![qi(1000), qi(1_000_001)]];
        let mut st = Stats::default();
        let (u, hr) = lll_gram(&h, &mut st);
        // reduced basis has squared norms 1 and 1
        assert_eq!(hr[0][0], qi(1));
        assert_eq!(hr[1][1], qi(1));
        let (bb, mu) = gso(&hr, &mut st);
        let cvp = Cvp { r: 2, bb: &bb, mu: &mu };
        // target half-integer in both coordinates: four tied minimizers, distance 1/2
        let (d, ys) = cvp.closest(&[qr(1, 2), qr(1, 2)], &mut st);
        assert_eq!(d, qr(1, 2));
        assert_eq!(ys.len(), 4);
        let _ = u;
    }

    #[test]
    fn box_schedule_small() {
        let b = box_schedule(1, 8);
        assert_eq!(b.l, 5);
        assert_eq!(b.steps.len(), 5);
        // W_1 = ceil(40 * 256^{3/5}) with 256^{0.6} = 27.857...
        let w1 = &b.steps[1].w;
        let expect = (40.0 * 256f64.powf(0.6)).ceil() as u64;
        assert_eq!(w1.to_u64().unwrap(), expect);
        // W_l <= 2 * 41^{5/2}
        assert!((b.w_l.to_f64().unwrap()) <= 2.0 * 41f64.powf(2.5));
        // enumerated paths do not exceed the paper's bound
        for m in 1..=6 {
            for lg in [8u32, 16, 24, 32] {
                let s = box_schedule(m, lg);
                assert!(s.log2_paths <= s.log2_np_bound + 1e-9, "m={m} lg={lg}");
                assert_eq!(s.vars, m * (2 * s.l + 1));
            }
        }
        // l for the four frozen box sizes
        assert_eq!([8, 16, 24, 32].map(|g| box_schedule(1, g).l), [5, 6, 7, 7]);
    }

    #[test]
    fn orthant_counts_and_volume() {
        // exact m=2: #{(a,b) >= 0 : a^2 + b^2 <= 25} = 1 + 2*5 + ... compare against brute force
        let mut bf = 0u64;
        for a in 0..=5u64 {
            for b in 0..=5u64 {
                if a * a + b * b <= 25 {
                    bf += 1;
                }
            }
        }
        assert_eq!(count_orthant(2, 25), bf);
        let mut bf3 = 0u64;
        for a in 0..=5u64 {
            for b in 0..=5u64 {
                for c in 0..=5u64 {
                    if a * a + b * b + c * c <= 25 {
                        bf3 += 1;
                    }
                }
            }
        }
        assert_eq!(count_orthant(3, 25), bf3);
        // volume formula tracks the exact count at m = 3 (large radius)
        let ex = (count_orthant(3, 3 * 10_000u64.pow(2)) as f64).log2();
        let m = 3u32;
        let rho2: f64 = 3.0 * 1e8;
        let ln_v = 1.5 * std::f64::consts::PI.ln() + 1.5 * rho2.ln() - ln_gamma_half(m) - 3.0 * std::f64::consts::LN_2;
        assert!((ln_v / std::f64::consts::LN_2 - ex).abs() < 1e-3);
    }

    #[test]
    fn seeds_are_order_independent_and_distinct() {
        let m = master_seed();
        let a = stream_seed(&m, "phase_C", "A:s=2:eps=2^-2", 0);
        let b = stream_seed(&m, "phase_C", "A:s=2:eps=2^-2", 0);
        let c = stream_seed(&m, "phase_C", "A:s=2:eps=2^-2", 1);
        let d = stream_seed(&m, "phase_beta", "A:s=2:eps=2^-2", 0);
        assert_eq!(a, b);
        assert!(a != c && a != d);
        let i1 = gen_instance(&m, 2, 2, 1);
        let i2 = gen_instance(&m, 2, 2, 1);
        assert_eq!(i1.c, i2.c);
        assert_eq!(i1.a, i2.a);
    }

    #[test]
    fn fit_line_exact() {
        let (a, c, hw, n) = fit_line(&[1.0, 2.0, 3.0, 4.0], &[3.0, 5.0, 7.0, 9.0]);
        assert!((a - 1.0).abs() < 1e-12 && (c - 2.0).abs() < 1e-12 && hw < 1e-9 && n == 4);
    }

    fn check_instance(s: usize, eps_exp: u32, rep: u32, p: usize) -> (f64, f64) {
        let inst = gen_instance(&master_seed(), s, eps_exp, rep);
        let ev = evaluate(&inst, p, 0);
        let (re, im) = eval_f64(&ev);
        let (dre, dim, _) = direct_sum(&inst);
        let err = ((re - dre).powi(2) + (im - dim).powi(2)).sqrt();
        let mag = dre.hypot(dim);
        (err, mag)
    }

    #[test]
    fn recursion_matches_direct_s1() {
        for rep in 0..2 {
            let (err, mag) = check_instance(1, 2, rep, 48);
            assert!(mag > 1e-3, "sum should be non-degenerate: {mag}");
            assert!(err / mag < 2f64.powi(-40), "rel err {} at rep {rep}", err / mag);
        }
    }

    #[test]
    fn recursion_matches_direct_s2() {
        let (err, mag) = check_instance(2, 2, 0, 48);
        assert!(mag > 1e-3, "sum should be non-degenerate: {mag}");
        assert!(err / mag < 2f64.powi(-40), "rel err {}", err / mag);
    }
}
