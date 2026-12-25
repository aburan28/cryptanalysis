#![forbid(unsafe_code)]

use std::collections::HashMap;
use std::env;
use std::fs;
use std::time::Instant;

// ---------------------------------------------------------------------------
// Operation counter & prime-field arithmetic
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
struct OpCounter {
    group_ops: u64,
    muls: u64,
    adds: u64,
    invs: u64,
}

impl OpCounter {
    fn weighted_fops(&self) -> u64 {
        10 * self.muls + self.adds + 200 * self.invs
    }
}

#[inline]
fn fp_add_raw(a: u64, b: u64, p: u64) -> u64 {
    let s = a + b;
    if s >= p { s - p } else { s }
}

#[inline]
fn fp_sub_raw(a: u64, b: u64, p: u64) -> u64 {
    if a >= b { a - b } else { a + p - b }
}

#[inline]
fn fp_neg_raw(a: u64, p: u64) -> u64 {
    if a == 0 { 0 } else { p - a }
}

#[inline]
fn fp_mul_raw(a: u64, b: u64, p: u64) -> u64 {
    ((u128::from(a) * u128::from(b)) % u128::from(p)) as u64
}

fn fp_pow_raw(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut acc = 1u64;
    base %= p;
    while exp > 0 {
        if exp & 1 == 1 {
            acc = fp_mul_raw(acc, base, p);
        }
        base = fp_mul_raw(base, base, p);
        exp >>= 1;
    }
    acc
}

fn fp_inv_raw(a: u64, p: u64) -> u64 {
    assert!(a != 0 && a < p, "division by zero in F_p");
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = i128::from(p);
    let mut new_r: i128 = i128::from(a);
    while new_r != 0 {
        let q = r / new_r;
        let tmp_t = t - q * new_t;
        t = new_t;
        new_t = tmp_t;
        let tmp_r = r - q * new_r;
        r = new_r;
        new_r = tmp_r;
    }
    assert_eq!(r, 1, "element not invertible mod p");
    if t < 0 {
        t += i128::from(p);
    }
    t as u64
}

#[inline]
fn fp_add(a: u64, b: u64, p: u64, c: &mut OpCounter) -> u64 {
    c.adds += 1;
    fp_add_raw(a, b, p)
}

#[inline]
fn fp_sub(a: u64, b: u64, p: u64, c: &mut OpCounter) -> u64 {
    c.adds += 1;
    fp_sub_raw(a, b, p)
}

#[inline]
fn fp_neg(a: u64, p: u64, c: &mut OpCounter) -> u64 {
    c.adds += 1;
    fp_neg_raw(a, p)
}

#[inline]
fn fp_mul(a: u64, b: u64, p: u64, c: &mut OpCounter) -> u64 {
    c.muls += 1;
    fp_mul_raw(a, b, p)
}

#[inline]
fn fp_inv(a: u64, p: u64, c: &mut OpCounter) -> u64 {
    c.invs += 1;
    fp_inv_raw(a, p)
}

// ---------------------------------------------------------------------------
// Deterministic PRNG (SplitMix64)
// ---------------------------------------------------------------------------

struct Rng64 {
    state: u64,
}

impl Rng64 {
    fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    fn range_nonzero(&mut self, upper: u64) -> u64 {
        1 + (self.next_u64() % (upper - 1))
    }
}

// ---------------------------------------------------------------------------
// Short Weierstrass curve: Y^2 = X^3 + a X + b
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
enum SwPoint {
    Infinity,
    Affine(u64, u64),
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct SwCurve {
    p: u64,
    a: u64,
    b: u64,
}

impl SwCurve {
    fn is_on_curve(&self, pt: SwPoint) -> bool {
        match pt {
            SwPoint::Infinity => true,
            SwPoint::Affine(x, y) => {
                let lhs = fp_mul_raw(y, y, self.p);
                let x2 = fp_mul_raw(x, x, self.p);
                let x3 = fp_mul_raw(x2, x, self.p);
                let ax = fp_mul_raw(self.a, x, self.p);
                let rhs = fp_add_raw(fp_add_raw(x3, ax, self.p), self.b, self.p);
                lhs == rhs
            }
        }
    }

    fn j_invariant(&self) -> u64 {
        let a3 = fp_mul_raw(fp_mul_raw(self.a, self.a, self.p), self.a, self.p);
        let b2 = fp_mul_raw(self.b, self.b, self.p);
        let four_a3 = fp_mul_raw(4, a3, self.p);
        let disc = fp_add_raw(four_a3, fp_mul_raw(27, b2, self.p), self.p);
        let num = fp_mul_raw(1728 % self.p, four_a3, self.p);
        fp_mul_raw(num, fp_inv_raw(disc, self.p), self.p)
    }

    fn neg(&self, pt: SwPoint, c: &mut OpCounter) -> SwPoint {
        match pt {
            SwPoint::Infinity => SwPoint::Infinity,
            SwPoint::Affine(x, y) => SwPoint::Affine(x, fp_neg(y, self.p, c)),
        }
    }

    fn add(&self, p1: SwPoint, p2: SwPoint, c: &mut OpCounter) -> SwPoint {
        c.group_ops += 1;
        match (p1, p2) {
            (SwPoint::Infinity, q) | (q, SwPoint::Infinity) => q,
            (SwPoint::Affine(x1, y1), SwPoint::Affine(x2, y2)) => {
                if x1 == x2 {
                    if fp_add_raw(y1, y2, self.p) == 0 {
                        return SwPoint::Infinity;
                    }
                    // Point doubling: lam = (3 x1^2 + a) / (2 y1)
                    let x1_sq = fp_mul(x1, x1, self.p, c);
                    let two_x1_sq = fp_add(x1_sq, x1_sq, self.p, c);
                    let three_x1_sq = fp_add(two_x1_sq, x1_sq, self.p, c);
                    let num = fp_add(three_x1_sq, self.a, self.p, c);
                    let den = fp_add(y1, y1, self.p, c);
                    let inv_den = fp_inv(den, self.p, c);
                    let lam = fp_mul(num, inv_den, self.p, c);
                    let lam2 = fp_mul(lam, lam, self.p, c);
                    let two_x1 = fp_add(x1, x1, self.p, c);
                    let x3 = fp_sub(lam2, two_x1, self.p, c);
                    let dx = fp_sub(x1, x3, self.p, c);
                    let y3 = fp_sub(fp_mul(lam, dx, self.p, c), y1, self.p, c);
                    SwPoint::Affine(x3, y3)
                } else {
                    // Distinct affine addition: 3M + 6A + 1I
                    let dx = fp_sub(x2, x1, self.p, c);
                    let dy = fp_sub(y2, y1, self.p, c);
                    let inv_dx = fp_inv(dx, self.p, c);
                    let lam = fp_mul(dy, inv_dx, self.p, c);
                    let lam2 = fp_mul(lam, lam, self.p, c);
                    let x3 = fp_sub(fp_sub(lam2, x1, self.p, c), x2, self.p, c);
                    let y3 = fp_sub(fp_mul(lam, fp_sub(x1, x3, self.p, c), self.p, c), y1, self.p, c);
                    SwPoint::Affine(x3, y3)
                }
            }
        }
    }

    fn sub(&self, p1: SwPoint, p2: SwPoint, c: &mut OpCounter) -> SwPoint {
        let neg_p2 = self.neg(p2, c);
        self.add(p1, neg_p2, c)
    }

    fn scalar_mul_raw(&self, mut pt: SwPoint, mut k: u64) -> SwPoint {
        let mut dummy = OpCounter::default();
        let mut acc = SwPoint::Infinity;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, pt, &mut dummy);
            }
            pt = self.add(pt, pt, &mut dummy);
            k >>= 1;
        }
        acc
    }
}

// ---------------------------------------------------------------------------
// Montgomery curve: B y^2 = x^3 + A x^2 + x  (with B = -1 mod p)
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
enum MontPoint {
    Infinity,
    Affine(u64, u64),
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct MontCurve {
    p: u64,
    a: u64,
    b: u64,
    inv_3: u64,
    inv_b: u64,
    a_over_3: u64,
    a_over_3b: u64,
}

impl MontCurve {
    fn new(p: u64, a: u64, b: u64) -> Self {
        let inv_3 = fp_inv_raw(3, p);
        let inv_b = fp_inv_raw(b, p);
        let a_over_3 = fp_mul_raw(a, inv_3, p);
        let a_over_3b = fp_mul_raw(a_over_3, inv_b, p);
        Self {
            p,
            a,
            b,
            inv_3,
            inv_b,
            a_over_3,
            a_over_3b,
        }
    }

    fn is_on_curve(&self, pt: MontPoint) -> bool {
        match pt {
            MontPoint::Infinity => true,
            MontPoint::Affine(x, y) => {
                let lhs = fp_mul_raw(self.b, fp_mul_raw(y, y, self.p), self.p);
                let x2 = fp_mul_raw(x, x, self.p);
                let x3 = fp_mul_raw(x2, x, self.p);
                let ax2 = fp_mul_raw(self.a, x2, self.p);
                let rhs = fp_add_raw(fp_add_raw(x3, ax2, self.p), x, self.p);
                lhs == rhs
            }
        }
    }

    fn sw_curve(self) -> SwCurve {
        let a2 = fp_mul_raw(self.a, self.a, self.p);
        let inv_b2 = fp_mul_raw(self.inv_b, self.inv_b, self.p);
        let sw_a = fp_mul_raw(
            fp_mul_raw(fp_sub_raw(3, a2, self.p), self.inv_3, self.p),
            inv_b2,
            self.p,
        );
        let a3 = fp_mul_raw(a2, self.a, self.p);
        let num_b = fp_sub_raw(
            fp_mul_raw(2, a3, self.p),
            fp_mul_raw(9, self.a, self.p),
            self.p,
        );
        let inv_27 = fp_mul_raw(fp_mul_raw(self.inv_3, self.inv_3, self.p), self.inv_3, self.p);
        let inv_b3 = fp_mul_raw(inv_b2, self.inv_b, self.p);
        let sw_b = fp_mul_raw(fp_mul_raw(num_b, inv_27, self.p), inv_b3, self.p);
        SwCurve {
            p: self.p,
            a: sw_a,
            b: sw_b,
        }
    }

    fn ed_curve(self) -> EdCurve {
        let a_ed = fp_mul_raw(fp_add_raw(self.a, 2, self.p), self.inv_b, self.p);
        let d_ed = fp_mul_raw(fp_sub_raw(self.a, 2, self.p), self.inv_b, self.p);
        EdCurve {
            p: self.p,
            a: a_ed,
            d: d_ed,
        }
    }

    fn map_to_sw(self, pt: MontPoint, c: &mut OpCounter) -> SwPoint {
        match pt {
            MontPoint::Infinity => SwPoint::Infinity,
            MontPoint::Affine(x, y) => {
                let sx = fp_add(fp_mul(x, self.inv_b, self.p, c), self.a_over_3b, self.p, c);
                let sy = fp_mul(y, self.inv_b, self.p, c);
                SwPoint::Affine(sx, sy)
            }
        }
    }

    fn map_from_sw(self, pt: SwPoint, c: &mut OpCounter) -> MontPoint {
        match pt {
            SwPoint::Infinity => MontPoint::Infinity,
            SwPoint::Affine(sx, sy) => {
                let mx = if self.b == self.p - 1 {
                    fp_sub(fp_neg(sx, self.p, c), self.a_over_3, self.p, c)
                } else {
                    fp_sub(fp_mul(self.b, sx, self.p, c), self.a_over_3, self.p, c)
                };
                let my = if self.b == self.p - 1 {
                    fp_neg(sy, self.p, c)
                } else {
                    fp_mul(self.b, sy, self.p, c)
                };
                MontPoint::Affine(mx, my)
            }
        }
    }

    fn map_to_ed(self, pt: MontPoint, c: &mut OpCounter) -> EdPoint {
        match pt {
            MontPoint::Infinity => EdPoint(0, 1),
            MontPoint::Affine(0, 0) => EdPoint(0, self.p - 1),
            MontPoint::Affine(x, y) => {
                // u = x / y, v = (x - 1) / (x + 1), using 2-way batch inversion
                let x_minus_1 = fp_sub(x, 1, self.p, c);
                let x_plus_1 = fp_add(x, 1, self.p, c);
                let prod = fp_mul(y, x_plus_1, self.p, c);
                let inv_prod = fp_inv(prod, self.p, c);
                let inv_y = fp_mul(inv_prod, x_plus_1, self.p, c);
                let inv_xp1 = fp_mul(inv_prod, y, self.p, c);
                let u = fp_mul(x, inv_y, self.p, c);
                let v = fp_mul(x_minus_1, inv_xp1, self.p, c);
                EdPoint(u, v)
            }
        }
    }

    fn map_from_ed(self, pt: EdPoint, c: &mut OpCounter) -> MontPoint {
        let EdPoint(u, v) = pt;
        if u == 0 && v == 1 {
            return MontPoint::Infinity;
        }
        if u == 0 && v == self.p - 1 {
            return MontPoint::Affine(0, 0);
        }
        // x = (1 + v) / (1 - v), y = x / u
        let one_plus_v = fp_add(1, v, self.p, c);
        let one_minus_v = fp_sub(1, v, self.p, c);
        let prod = fp_mul(one_minus_v, u, self.p, c);
        let inv_prod = fp_inv(prod, self.p, c);
        let inv_omv = fp_mul(inv_prod, u, self.p, c);
        let x = fp_mul(one_plus_v, inv_omv, self.p, c);
        let y = fp_mul(one_plus_v, inv_prod, self.p, c);
        MontPoint::Affine(x, y)
    }

    fn neg(&self, pt: MontPoint, c: &mut OpCounter) -> MontPoint {
        match pt {
            MontPoint::Infinity => MontPoint::Infinity,
            MontPoint::Affine(x, y) => MontPoint::Affine(x, fp_neg(y, self.p, c)),
        }
    }

    fn add(&self, p1: MontPoint, p2: MontPoint, c: &mut OpCounter) -> MontPoint {
        c.group_ops += 1;
        match (p1, p2) {
            (MontPoint::Infinity, q) | (q, MontPoint::Infinity) => q,
            (MontPoint::Affine(x1, y1), MontPoint::Affine(x2, y2)) => {
                if x1 == x2 {
                    if fp_add_raw(y1, y2, self.p) == 0 {
                        return MontPoint::Infinity;
                    }
                    // Doubling on B y^2 = x^3 + A x^2 + x:
                    // lam = (3 x1^2 + 2 A x1 + 1) / (2 B y1)
                    let x1_sq = fp_mul(x1, x1, self.p, c);
                    let three_x1_sq = fp_add(fp_add(x1_sq, x1_sq, self.p, c), x1_sq, self.p, c);
                    let ax1 = fp_mul(self.a, x1, self.p, c);
                    let two_ax1 = fp_add(ax1, ax1, self.p, c);
                    let num = fp_add(fp_add(three_x1_sq, two_ax1, self.p, c), 1, self.p, c);
                    let two_y1 = fp_add(y1, y1, self.p, c);
                    let den = if self.b == self.p - 1 {
                        fp_neg(two_y1, self.p, c)
                    } else {
                        fp_mul(self.b, two_y1, self.p, c)
                    };
                    let inv_den = fp_inv(den, self.p, c);
                    let lam = fp_mul(num, inv_den, self.p, c);
                    let lam2 = fp_mul(lam, lam, self.p, c);
                    let b_lam2 = if self.b == self.p - 1 {
                        fp_neg(lam2, self.p, c)
                    } else {
                        fp_mul(self.b, lam2, self.p, c)
                    };
                    let two_x1 = fp_add(x1, x1, self.p, c);
                    let x3 = fp_sub(fp_sub(b_lam2, self.a, self.p, c), two_x1, self.p, c);
                    let y3 = fp_sub(fp_mul(lam, fp_sub(x1, x3, self.p, c), self.p, c), y1, self.p, c);
                    MontPoint::Affine(x3, y3)
                } else {
                    // Distinct affine addition on B y^2 = x^3 + A x^2 + x
                    let dx = fp_sub(x2, x1, self.p, c);
                    let dy = fp_sub(y2, y1, self.p, c);
                    let inv_dx = fp_inv(dx, self.p, c);
                    let lam = fp_mul(dy, inv_dx, self.p, c);
                    let lam2 = fp_mul(lam, lam, self.p, c);
                    let b_lam2 = if self.b == self.p - 1 {
                        fp_neg(lam2, self.p, c)
                    } else {
                        fp_mul(self.b, lam2, self.p, c)
                    };
                    let x3 = fp_sub(
                        fp_sub(fp_sub(b_lam2, self.a, self.p, c), x1, self.p, c),
                        x2,
                        self.p,
                        c,
                    );
                    let y3 = fp_sub(fp_mul(lam, fp_sub(x1, x3, self.p, c), self.p, c), y1, self.p, c);
                    MontPoint::Affine(x3, y3)
                }
            }
        }
    }

    fn sub(&self, p1: MontPoint, p2: MontPoint, c: &mut OpCounter) -> MontPoint {
        let neg_p2 = self.neg(p2, c);
        self.add(p1, neg_p2, c)
    }
}

// ---------------------------------------------------------------------------
// Complete Twisted Edwards curve: a u^2 + v^2 = 1 + d u^2 v^2
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
struct EdPoint(u64, u64);

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct EdCurve {
    p: u64,
    a: u64,
    d: u64,
}

impl EdCurve {
    fn is_on_curve(&self, pt: EdPoint) -> bool {
        let EdPoint(u, v) = pt;
        let u2 = fp_mul_raw(u, u, self.p);
        let v2 = fp_mul_raw(v, v, self.p);
        let lhs = fp_add_raw(fp_mul_raw(self.a, u2, self.p), v2, self.p);
        let rhs = fp_add_raw(1, fp_mul_raw(self.d, fp_mul_raw(u2, v2, self.p), self.p), self.p);
        lhs == rhs
    }

    fn neg(&self, pt: EdPoint, c: &mut OpCounter) -> EdPoint {
        EdPoint(fp_neg(pt.0, self.p, c), pt.1)
    }

    fn add(&self, p1: EdPoint, p2: EdPoint, c: &mut OpCounter) -> EdPoint {
        // Complete unified Twisted Edwards addition with 2-way Montgomery batch inversion:
        // 12M + 4A + 1I, 1 group_op
        c.group_ops += 1;
        let EdPoint(u1, v1) = p1;
        let EdPoint(u2, v2) = p2;
        let u1v2 = fp_mul(u1, v2, self.p, c);
        let v1u2 = fp_mul(v1, u2, self.p, c);
        let v1v2 = fp_mul(v1, v2, self.p, c);
        let u1u2 = fp_mul(u1, u2, self.p, c);
        let uv_prod = fp_mul(u1u2, v1v2, self.p, c);
        let t = fp_mul(self.d, uv_prod, self.p, c);
        let num_u = fp_add(u1v2, v1u2, self.p, c);
        let den_u = fp_add(1, t, self.p, c);
        let a_u1u2 = fp_mul(self.a, u1u2, self.p, c);
        let num_v = fp_sub(v1v2, a_u1u2, self.p, c);
        let den_v = fp_sub(1, t, self.p, c);
        let prod = fp_mul(den_u, den_v, self.p, c);
        let inv_prod = fp_inv(prod, self.p, c);
        let inv_u = fp_mul(inv_prod, den_v, self.p, c);
        let inv_v = fp_mul(inv_prod, den_u, self.p, c);
        let u3 = fp_mul(num_u, inv_u, self.p, c);
        let v3 = fp_mul(num_v, inv_v, self.p, c);
        EdPoint(u3, v3)
    }

    fn sub(&self, p1: EdPoint, p2: EdPoint, c: &mut OpCounter) -> EdPoint {
        let neg_p2 = self.neg(p2, c);
        self.add(p1, neg_p2, c)
    }
}

// ---------------------------------------------------------------------------
// Explicit Velu 2-isogeny on Short Weierstrass curves
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug)]
struct Velu2Isog {
    p: u64,
    x0: u64,
    v: u64,
    codomain: SwCurve,
}

impl Velu2Isog {
    fn from_kernel_x(domain: SwCurve, x0: u64) -> Self {
        assert!(
            domain.is_on_curve(SwPoint::Affine(x0, 0)),
            "kernel generator (x0, 0) not on domain curve"
        );
        let x0_sq = fp_mul_raw(x0, x0, domain.p);
        let v = fp_add_raw(fp_mul_raw(3, x0_sq, domain.p), domain.a, domain.p);
        let w = fp_mul_raw(x0, v, domain.p);
        let a_new = fp_sub_raw(domain.a, fp_mul_raw(5, v, domain.p), domain.p);
        let b_new = fp_sub_raw(domain.b, fp_mul_raw(7, w, domain.p), domain.p);
        Self {
            p: domain.p,
            x0,
            v,
            codomain: SwCurve {
                p: domain.p,
                a: a_new,
                b: b_new,
            },
        }
    }

    fn eval(&self, pt: SwPoint, c: &mut OpCounter) -> SwPoint {
        match pt {
            SwPoint::Infinity => SwPoint::Infinity,
            SwPoint::Affine(x, y) => {
                if x == self.x0 && y == 0 {
                    return SwPoint::Infinity;
                }
                let dx = fp_sub(x, self.x0, self.p, c);
                let idx = fp_inv(dx, self.p, c);
                let idx2 = fp_mul(idx, idx, self.p, c);
                let v_idx = fp_mul(self.v, idx, self.p, c);
                let x_new = fp_add(x, v_idx, self.p, c);
                let v_idx2 = fp_mul(self.v, idx2, self.p, c);
                let y_factor = fp_sub(1, v_idx2, self.p, c);
                let y_new = fp_mul(y, y_factor, self.p, c);
                SwPoint::Affine(x_new, y_new)
            }
        }
    }
}

// ---------------------------------------------------------------------------
// Curve instance bundle (E0 in SW/Mont/Ed + Velu chain E0 -> E1 -> E2)
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug)]
struct CurveSpec {
    p: u64,
    curve_idx: usize,
    mont_a: u64,
    mont_b: u64,
    order_r: u64,
    smooth_set_size: usize,
}

struct CurveBundle {
    spec: CurveSpec,
    mont: MontCurve,
    sw_e0: SwCurve,
    ed_e0: EdCurve,
    phi0: Velu2Isog,
    sw_e1: SwCurve,
    phi1: Velu2Isog,
    sw_e2: SwCurve,
    gen_e0: SwPoint,
}

impl CurveBundle {
    fn build(spec: CurveSpec) -> Self {
        let p = spec.p;
        let mont = MontCurve::new(p, spec.mont_a, spec.mont_b);
        let sw_e0 = mont.sw_curve();
        let ed_e0 = mont.ed_curve();

        // Kernel of phi0: image of (0, 0) in M0
        let mut dummy = OpCounter::default();
        let SwPoint::Affine(x0, y0) = mont.map_to_sw(MontPoint::Affine(0, 0), &mut dummy) else {
            panic!("(0,0) must map to affine 2-torsion");
        };
        assert_eq!(y0, 0);
        let phi0 = Velu2Isog::from_kernel_x(sw_e0, x0);
        let sw_e1 = phi0.codomain;

        // Order-4 point on M0: (1, sqrt(a_E)) since B = -1 => (-1) y^2 = A+2 => y^2 = a_E
        let y4 = fp_pow_raw(ed_e0.a, (p + 1) / 4, p);
        assert_eq!(fp_mul_raw(y4, y4, p), ed_e0.a, "a_E must be a square");
        let p4_mont = MontPoint::Affine(1, y4);
        assert!(mont.is_on_curve(p4_mont));
        let p4_sw = mont.map_to_sw(p4_mont, &mut dummy);
        let t1_sw = phi0.eval(p4_sw, &mut dummy);
        let SwPoint::Affine(x1, y1) = t1_sw else {
            panic!("phi0(P4) must be affine 2-torsion on E1");
        };
        assert_eq!(y1, 0);
        let phi1 = Velu2Isog::from_kernel_x(sw_e1, x1);
        let sw_e2 = phi1.codomain;

        // Check pairwise distinct j-invariants
        let j0 = sw_e0.j_invariant();
        let j1 = sw_e1.j_invariant();
        let j2 = sw_e2.j_invariant();
        assert!(
            j0 != j1 && j1 != j2 && j0 != j2,
            "j-invariants must be pairwise distinct"
        );

        // Find deterministic generator of prime-order subgroup G_r on E0
        let mut gen_e0 = SwPoint::Infinity;
        for x in 1..p {
            let x2 = fp_mul_raw(x, x, p);
            let rhs = fp_add_raw(
                fp_add_raw(fp_mul_raw(x2, x, p), fp_mul_raw(sw_e0.a, x, p), p),
                sw_e0.b,
                p,
            );
            let y = fp_pow_raw(rhs, (p + 1) / 4, p);
            if fp_mul_raw(y, y, p) == rhs && y != 0 {
                let cand = SwPoint::Affine(x, y);
                let g = sw_e0.scalar_mul_raw(cand, 4);
                if g != SwPoint::Infinity && sw_e0.scalar_mul_raw(g, spec.order_r) == SwPoint::Infinity
                {
                    gen_e0 = g;
                    break;
                }
            }
        }
        assert!(gen_e0 != SwPoint::Infinity, "failed to find subgroup generator");

        Self {
            spec,
            mont,
            sw_e0,
            ed_e0,
            phi0,
            sw_e1,
            phi1,
            sw_e2,
            gen_e0,
        }
    }

    fn sample_smooth_set_and_targets(
        &self,
        root_seed: u64,
        batch_id: u64,
        num_targets: usize,
    ) -> (Vec<SwPoint>, Vec<SwPoint>) {
        let seed_s3 = root_seed
            ^ (self.spec.p.wrapping_mul(0x9E37_79B9))
            ^ ((self.spec.curve_idx as u64).wrapping_mul(0x517C_C1B7));
        let mut rng_s3 = Rng64::new(seed_s3);
        let mut s3 = Vec::with_capacity(self.spec.smooth_set_size);
        let mut seen_k = HashMap::new();
        while s3.len() < self.spec.smooth_set_size {
            let k = rng_s3.range_nonzero(self.spec.order_r);
            if seen_k.contains_key(&k) {
                continue;
            }
            seen_k.insert(k, ());
            s3.push(self.sw_e0.scalar_mul_raw(self.gen_e0, k));
        }

        let seed_q = seed_s3 ^ (batch_id.wrapping_mul(0xA5A5_5A5A_1234_5678)) ^ 0xF00D_CAFE;
        let mut rng_q = Rng64::new(seed_q);
        let mut targets = Vec::with_capacity(num_targets);
        for _ in 0..num_targets {
            let k = rng_q.range_nonzero(self.spec.order_r);
            targets.push(self.sw_e0.scalar_mul_raw(self.gen_e0, k));
        }
        (s3, targets)
    }

    fn verify_s3_homomorphisms(&self, s3: &[SwPoint]) {
        let mut dummy = OpCounter::default();
        let s3_m: Vec<MontPoint> = s3.iter().map(|&pt| self.mont.map_from_sw(pt, &mut dummy)).collect();
        let s3_e: Vec<EdPoint> = s3_m.iter().map(|&pt| self.mont.map_to_ed(pt, &mut dummy)).collect();
        let s3_e1: Vec<SwPoint> = s3.iter().map(|&pt| self.phi0.eval(pt, &mut dummy)).collect();
        let s3_e2: Vec<SwPoint> = s3_e1.iter().map(|&pt| self.phi1.eval(pt, &mut dummy)).collect();

        for i in 0..s3.len() {
            assert!(self.sw_e0.is_on_curve(s3[i]));
            assert!(self.mont.is_on_curve(s3_m[i]));
            assert!(self.ed_e0.is_on_curve(s3_e[i]));
            assert!(self.sw_e1.is_on_curve(s3_e1[i]));
            assert!(self.sw_e2.is_on_curve(s3_e2[i]));
            for j in 0..s3.len() {
                let sum_sw = self.sw_e0.add(s3[i], s3[j], &mut dummy);
                let sum_m = self.mont.add(s3_m[i], s3_m[j], &mut dummy);
                let sum_e = self.ed_e0.add(s3_e[i], s3_e[j], &mut dummy);
                let sum_e1 = self.sw_e1.add(s3_e1[i], s3_e1[j], &mut dummy);
                let sum_e2 = self.sw_e2.add(s3_e2[i], s3_e2[j], &mut dummy);

                assert_eq!(self.mont.map_from_sw(sum_sw, &mut dummy), sum_m);
                assert_eq!(self.mont.map_to_sw(sum_m, &mut dummy), sum_sw);
                assert_eq!(self.mont.map_to_ed(sum_m, &mut dummy), sum_e);
                assert_eq!(self.mont.map_from_ed(sum_e, &mut dummy), sum_m);
                assert_eq!(self.phi0.eval(sum_sw, &mut dummy), sum_e1);
                assert_eq!(self.phi1.eval(sum_e1, &mut dummy), sum_e2);
            }
        }
    }
}

// ---------------------------------------------------------------------------
// Identical m = 3 MITM decoder across all 5 arms
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
struct ArmOutcome {
    arm: &'static str,
    counter: OpCounter,
    hits: usize,
    decomps: Vec<Option<(usize, usize, usize)>>,
}

fn run_arm_sw(
    arm: &'static str,
    curve: SwCurve,
    s3_e0: &[SwPoint],
    targets_e0: &[SwPoint],
    transport: impl Fn(SwPoint, &mut OpCounter) -> SwPoint,
) -> ArmOutcome {
    let mut c = OpCounter::default();
    let s3: Vec<SwPoint> = s3_e0.iter().map(|&pt| transport(pt, &mut c)).collect();
    let b = s3.len();

    let mut table: HashMap<SwPoint, (usize, usize)> = HashMap::with_capacity(b * (b + 1) / 2);
    for i in 0..b {
        for j in i..b {
            let sum = curve.add(s3[i], s3[j], &mut c);
            table.entry(sum).or_insert((i, j));
        }
    }

    let mut hits = 0usize;
    let mut decomps = Vec::with_capacity(targets_e0.len());
    let mut check_dummy = OpCounter::default();
    for &q_e0 in targets_e0 {
        let q = transport(q_e0, &mut c);
        let mut found = None;
        for (k, &pk) in s3.iter().enumerate() {
            let rem = curve.sub(q, pk, &mut c);
            if let Some(&(i, j)) = table.get(&rem) {
                let s12 = curve.add(s3[i], s3[j], &mut check_dummy);
                let s123 = curve.add(s12, s3[k], &mut check_dummy);
                assert_eq!(s123, q, "SW decomposition witness failed");
                found = Some((i, j, k));
                hits += 1;
                break;
            }
        }
        decomps.push(found);
    }

    ArmOutcome {
        arm,
        counter: c,
        hits,
        decomps,
    }
}

fn run_arm_mont(
    bundle: &CurveBundle,
    s3_e0: &[SwPoint],
    targets_e0: &[SwPoint],
) -> ArmOutcome {
    let mut c = OpCounter::default();
    let s3: Vec<MontPoint> = s3_e0.iter().map(|&pt| bundle.mont.map_from_sw(pt, &mut c)).collect();
    let b = s3.len();

    let mut table: HashMap<MontPoint, (usize, usize)> = HashMap::with_capacity(b * (b + 1) / 2);
    for i in 0..b {
        for j in i..b {
            let sum = bundle.mont.add(s3[i], s3[j], &mut c);
            table.entry(sum).or_insert((i, j));
        }
    }

    let mut hits = 0usize;
    let mut decomps = Vec::with_capacity(targets_e0.len());
    let mut check_dummy = OpCounter::default();
    for &q_e0 in targets_e0 {
        let q = bundle.mont.map_from_sw(q_e0, &mut c);
        let mut found = None;
        for (k, &pk) in s3.iter().enumerate() {
            let rem = bundle.mont.sub(q, pk, &mut c);
            if let Some(&(i, j)) = table.get(&rem) {
                let s12 = bundle.mont.add(s3[i], s3[j], &mut check_dummy);
                let s123 = bundle.mont.add(s12, s3[k], &mut check_dummy);
                assert_eq!(s123, q, "Montgomery decomposition witness failed");
                found = Some((i, j, k));
                hits += 1;
                break;
            }
        }
        decomps.push(found);
    }

    ArmOutcome {
        arm: "mont_e0",
        counter: c,
        hits,
        decomps,
    }
}

fn run_arm_ed(
    bundle: &CurveBundle,
    s3_e0: &[SwPoint],
    targets_e0: &[SwPoint],
) -> ArmOutcome {
    let mut c = OpCounter::default();
    let s3: Vec<EdPoint> = s3_e0
        .iter()
        .map(|&pt| {
            let m = bundle.mont.map_from_sw(pt, &mut c);
            bundle.mont.map_to_ed(m, &mut c)
        })
        .collect();
    let b = s3.len();

    let mut table: HashMap<EdPoint, (usize, usize)> = HashMap::with_capacity(b * (b + 1) / 2);
    for i in 0..b {
        for j in i..b {
            let sum = bundle.ed_e0.add(s3[i], s3[j], &mut c);
            table.entry(sum).or_insert((i, j));
        }
    }

    let mut hits = 0usize;
    let mut decomps = Vec::with_capacity(targets_e0.len());
    let mut check_dummy = OpCounter::default();
    for &q_e0 in targets_e0 {
        let m = bundle.mont.map_from_sw(q_e0, &mut c);
        let q = bundle.mont.map_to_ed(m, &mut c);
        let mut found = None;
        for (k, &pk) in s3.iter().enumerate() {
            let rem = bundle.ed_e0.sub(q, pk, &mut c);
            if let Some(&(i, j)) = table.get(&rem) {
                let s12 = bundle.ed_e0.add(s3[i], s3[j], &mut check_dummy);
                let s123 = bundle.ed_e0.add(s12, s3[k], &mut check_dummy);
                assert_eq!(s123, q, "Twisted Edwards decomposition witness failed");
                found = Some((i, j, k));
                hits += 1;
                break;
            }
        }
        decomps.push(found);
    }

    ArmOutcome {
        arm: "ed_e0",
        counter: c,
        hits,
        decomps,
    }
}

fn run_all_arms(
    bundle: &CurveBundle,
    s3_e0: &[SwPoint],
    targets_e0: &[SwPoint],
) -> Vec<ArmOutcome> {
    let sw_e0 = run_arm_sw("sw_e0", bundle.sw_e0, s3_e0, targets_e0, |pt, _| pt);
    let mont_e0 = run_arm_mont(bundle, s3_e0, targets_e0);
    let ed_e0 = run_arm_ed(bundle, s3_e0, targets_e0);
    let sw_e1 = run_arm_sw("sw_e1", bundle.sw_e1, s3_e0, targets_e0, |pt, c| {
        bundle.phi0.eval(pt, c)
    });
    let sw_e2 = run_arm_sw("sw_e2", bundle.sw_e2, s3_e0, targets_e0, |pt, c| {
        let p1 = bundle.phi0.eval(pt, c);
        bundle.phi1.eval(p1, c)
    });

    let all = vec![sw_e0, mont_e0, ed_e0, sw_e1, sw_e2];
    for arm in &all[1..] {
        assert_eq!(
            arm.decomps, all[0].decomps,
            "decomposition parity mismatch on arm {}",
            arm.arm
        );
        assert_eq!(
            arm.counter.group_ops, all[0].counter.group_ops,
            "group_ops parity mismatch on arm {}",
            arm.arm
        );
    }
    all
}

fn default_specs() -> Vec<CurveSpec> {
    vec![
        CurveSpec {
            p: 131_071,
            curve_idx: 0,
            mont_a: 46,
            mont_b: 131_070,
            order_r: 32_797,
            smooth_set_size: 64,
        },
        CurveSpec {
            p: 131_071,
            curve_idx: 1,
            mont_a: 64,
            mont_b: 131_070,
            order_r: 32_713,
            smooth_set_size: 64,
        },
        CurveSpec {
            p: 262_147,
            curve_idx: 0,
            mont_a: 31,
            mont_b: 262_146,
            order_r: 65_423,
            smooth_set_size: 80,
        },
        CurveSpec {
            p: 262_147,
            curve_idx: 1,
            mont_a: 66,
            mont_b: 262_146,
            order_r: 65_563,
            smooth_set_size: 80,
        },
    ]
}

fn run_otto_single(arm_name: &str, seed: u64) {
    let specs = default_specs();
    // Map seed deterministically across the 4 curves and target batches
    let spec = specs[(seed as usize) % specs.len()];
    let bundle = CurveBundle::build(spec);
    let (s3, targets) = bundle.sample_smooth_set_and_targets(2_026_122_010, seed, 64);

    let outcome = match arm_name {
        "sw_e0" => run_arm_sw("sw_e0", bundle.sw_e0, &s3, &targets, |pt, _| pt),
        "mont_e0" => run_arm_mont(&bundle, &s3, &targets),
        "ed_e0" => run_arm_ed(&bundle, &s3, &targets),
        "sw_e1" => run_arm_sw("sw_e1", bundle.sw_e1, &s3, &targets, |pt, c| {
            bundle.phi0.eval(pt, c)
        }),
        "sw_e2" => run_arm_sw("sw_e2", bundle.sw_e2, &s3, &targets, |pt, c| {
            let p1 = bundle.phi0.eval(pt, c);
            bundle.phi1.eval(p1, c)
        }),
        other => panic!("unknown --otto-arm: {other}"),
    };

    println!(
        "{{\"group_ops\":{},\"muls\":{},\"adds\":{},\"invs\":{},\"weighted_fops\":{},\"hits\":{}}}",
        outcome.counter.group_ops,
        outcome.counter.muls,
        outcome.counter.adds,
        outcome.counter.invs,
        outcome.counter.weighted_fops(),
        outcome.hits
    );
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut out_path: Option<String> = None;
    let mut otto_arm: Option<String> = None;
    let mut otto_seed: Option<u64> = None;

    let mut idx = 1;
    while idx < args.len() {
        match args[idx].as_str() {
            "--out" => {
                idx += 1;
                out_path = Some(args[idx].clone());
            }
            "--otto-arm" => {
                idx += 1;
                otto_arm = Some(args[idx].clone());
            }
            "--seed" => {
                idx += 1;
                otto_seed = Some(args[idx].parse().expect("valid u64 seed"));
            }
            other => panic!("unknown argument: {other}"),
        }
        idx += 1;
    }

    if let Some(arm) = otto_arm {
        let seed = otto_seed.expect("--seed required with --otto-arm");
        run_otto_single(&arm, seed);
        return;
    }

    let t0 = Instant::now();
    let root_seed: u64 = 2_026_122_010;
    let num_targets: usize = 256;
    let specs = default_specs();

    let mut cell_jsons = Vec::new();
    let mut min_fop_ratio = f64::INFINITY;
    let mut max_fop_ratio = 0.0_f64;
    let mut max_group_ratio_dev = 0.0_f64;
    let mut total_s3_pairs_checked: u64 = 0;

    for spec in &specs {
        let bundle = CurveBundle::build(*spec);
        let (s3, targets) = bundle.sample_smooth_set_and_targets(root_seed, 0, num_targets);
        bundle.verify_s3_homomorphisms(&s3);
        total_s3_pairs_checked += (s3.len() * s3.len()) as u64;

        let outcomes = run_all_arms(&bundle, &s3, &targets);
        let base_g = outcomes[0].counter.group_ops as f64;
        let base_w = outcomes[0].counter.weighted_fops() as f64;

        let mut arm_jsons = Vec::new();
        for o in &outcomes {
            let g_ratio = (o.counter.group_ops as f64) / base_g;
            let w_ratio = (o.counter.weighted_fops() as f64) / base_w;
            max_group_ratio_dev = max_group_ratio_dev.max((g_ratio - 1.0).abs());
            if o.arm != "sw_e0" {
                min_fop_ratio = min_fop_ratio.min(w_ratio);
                max_fop_ratio = max_fop_ratio.max(w_ratio);
            }
            arm_jsons.push(format!(
                concat!(
                    "        {{\n",
                    "          \"arm\": \"{}\",\n",
                    "          \"hits\": {},\n",
                    "          \"group_ops\": {},\n",
                    "          \"muls\": {},\n",
                    "          \"adds\": {},\n",
                    "          \"invs\": {},\n",
                    "          \"weighted_fops\": {},\n",
                    "          \"group_op_ratio\": {:.6},\n",
                    "          \"weighted_fop_ratio\": {:.6}\n",
                    "        }}"
                ),
                o.arm,
                o.hits,
                o.counter.group_ops,
                o.counter.muls,
                o.counter.adds,
                o.counter.invs,
                o.counter.weighted_fops(),
                g_ratio,
                w_ratio
            ));
        }

        cell_jsons.push(format!(
            concat!(
                "    {{\n",
                "      \"p\": {},\n",
                "      \"curve_idx\": {},\n",
                "      \"mont_A\": {},\n",
                "      \"mont_B\": {},\n",
                "      \"order_r\": {},\n",
                "      \"smooth_set_size\": {},\n",
                "      \"targets\": {},\n",
                "      \"j_invariants\": [{}, {}, {}],\n",
                "      \"parity_mismatches\": 0,\n",
                "      \"arms\": [\n{}\n      ]\n",
                "    }}"
            ),
            spec.p,
            spec.curve_idx,
            spec.mont_a,
            spec.mont_b,
            spec.order_r,
            spec.smooth_set_size,
            num_targets,
            bundle.sw_e0.j_invariant(),
            bundle.sw_e1.j_invariant(),
            bundle.sw_e2.j_invariant(),
            arm_jsons.join(",\n")
        ));
    }

    let elapsed = t0.elapsed().as_secs_f64();
    let p1_pass = max_group_ratio_dev == 0.0;
    let p2_pass = (0.55..=1.50).contains(&min_fop_ratio) && (0.55..=1.50).contains(&max_fop_ratio);
    let falsifier_fired = min_fop_ratio <= 0.50;

    let summary = format!(
        concat!(
            "{{\n",
            "  \"study_id\": \"L10-DECODER-TRANSPORT-20261220\",\n",
            "  \"root_seed\": {},\n",
            "  \"targets_per_curve\": {},\n",
            "  \"elapsed_seconds\": {:.6},\n",
            "  \"total_s3_pairs_homomorphism_checked\": {},\n",
            "  \"max_group_op_ratio_dev\": {:.6},\n",
            "  \"min_weighted_fop_ratio\": {:.6},\n",
            "  \"max_weighted_fop_ratio\": {:.6},\n",
            "  \"p1_pass\": {},\n",
            "  \"p2_pass\": {},\n",
            "  \"falsifier_fired\": {},\n",
            "  \"cells\": [\n{}\n  ]\n",
            "}}\n"
        ),
        root_seed,
        num_targets,
        elapsed,
        total_s3_pairs_checked,
        max_group_ratio_dev,
        min_fop_ratio,
        max_fop_ratio,
        p1_pass,
        p2_pass,
        falsifier_fired,
        cell_jsons.join(",\n")
    );

    if let Some(path) = out_path {
        fs::write(&path, &summary).expect("failed to write summary JSON");
    }
    print!("{summary}");
}

// ---------------------------------------------------------------------------
// Unit tests: 100% exhaustive pair homomorphism checks & MITM parity
// ---------------------------------------------------------------------------

#[cfg(test)]
mod tests {
    use super::*;

    fn find_small_cofactor_4r_curve(p: u64) -> (MontCurve, Vec<SwPoint>) {
        // Find smallest A >= 3 with B = p-1, a_E = -(A+2) square, d_E = -(A-2) non-square
        // and collect 100% of points on E0(F_p).
        for a in 3..p {
            let b = p - 1;
            let mont = MontCurve::new(p, a, b);
            let ed = mont.ed_curve();
            let leg_a = fp_pow_raw(ed.a, (p - 1) / 2, p);
            let leg_d = fp_pow_raw(ed.d, (p - 1) / 2, p);
            if leg_a != 1 || leg_d != p - 1 {
                continue;
            }
            let sw = mont.sw_curve();
            let mut pts = vec![SwPoint::Infinity];
            for x in 0..p {
                let rhs = fp_add_raw(
                    fp_add_raw(fp_mul_raw(fp_mul_raw(x, x, p), x, p), fp_mul_raw(sw.a, x, p), p),
                    sw.b,
                    p,
                );
                if rhs == 0 {
                    pts.push(SwPoint::Affine(x, 0));
                } else {
                    let y = fp_pow_raw(rhs, (p + 1) / 4, p);
                    if fp_mul_raw(y, y, p) == rhs {
                        pts.push(SwPoint::Affine(x, y));
                        pts.push(SwPoint::Affine(x, p - y));
                    }
                }
            }
            if pts.len() % 4 == 0 {
                return (mont, pts);
            }
        }
        panic!("no suitable curve found");
    }

    #[test]
    fn exhaustive_birational_homomorphism_p107() {
        let p = 107u64; // 107 = 3 mod 4
        let (mont, sw_pts) = find_small_cofactor_4r_curve(p);
        let sw = mont.sw_curve();
        let ed = mont.ed_curve();
        let mut c = OpCounter::default();

        let mont_pts: Vec<MontPoint> = sw_pts.iter().map(|&pt| mont.map_from_sw(pt, &mut c)).collect();
        let ed_pts: Vec<EdPoint> = mont_pts.iter().map(|&pt| mont.map_to_ed(pt, &mut c)).collect();

        // 100% of points on curve + roundtrip bijections
        for i in 0..sw_pts.len() {
            assert!(sw.is_on_curve(sw_pts[i]));
            assert!(mont.is_on_curve(mont_pts[i]));
            assert!(ed.is_on_curve(ed_pts[i]));
            assert_eq!(mont.map_to_sw(mont_pts[i], &mut c), sw_pts[i]);
            assert_eq!(mont.map_from_ed(ed_pts[i], &mut c), mont_pts[i]);
        }

        // 100% of ALL pairs (P, Q) in E(F_107) x E(F_107): phi(P + Q) == phi(P) + phi(Q)
        for i in 0..sw_pts.len() {
            for j in 0..sw_pts.len() {
                let sum_sw = sw.add(sw_pts[i], sw_pts[j], &mut c);
                let sum_m = mont.add(mont_pts[i], mont_pts[j], &mut c);
                let sum_e = ed.add(ed_pts[i], ed_pts[j], &mut c);
                assert_eq!(mont.map_from_sw(sum_sw, &mut c), sum_m);
                assert_eq!(mont.map_to_sw(sum_m, &mut c), sum_sw);
                assert_eq!(mont.map_to_ed(sum_m, &mut c), sum_e);
                assert_eq!(mont.map_from_ed(sum_e, &mut c), sum_m);
            }
        }
    }

    #[test]
    fn exhaustive_velu_2isogeny_chain_homomorphism_p107() {
        let p = 107u64;
        let (mont, sw_pts) = find_small_cofactor_4r_curve(p);
        let sw_e0 = mont.sw_curve();
        let ed_e0 = mont.ed_curve();
        let mut c = OpCounter::default();

        let SwPoint::Affine(x0, 0) = mont.map_to_sw(MontPoint::Affine(0, 0), &mut c) else {
            panic!("expected 2-torsion");
        };
        let phi0 = Velu2Isog::from_kernel_x(sw_e0, x0);
        let sw_e1 = phi0.codomain;

        let y4 = fp_pow_raw(ed_e0.a, (p + 1) / 4, p);
        let p4_sw = mont.map_to_sw(MontPoint::Affine(1, y4), &mut c);
        let SwPoint::Affine(x1, 0) = phi0.eval(p4_sw, &mut c) else {
            panic!("expected non-backtracking 2-torsion on E1");
        };
        let phi1 = Velu2Isog::from_kernel_x(sw_e1, x1);
        let sw_e2 = phi1.codomain;

        // Verify 100% of ALL pairs (P, Q) on E0(F_107) satisfy phi0(P+Q) == phi0(P)+phi0(Q)
        // and phi1(phi0(P+Q)) == phi1(phi0(P)) + phi1(phi0(Q))
        let e1_pts: Vec<SwPoint> = sw_pts.iter().map(|&pt| phi0.eval(pt, &mut c)).collect();
        let e2_pts: Vec<SwPoint> = e1_pts.iter().map(|&pt| phi1.eval(pt, &mut c)).collect();

        for i in 0..sw_pts.len() {
            assert!(sw_e1.is_on_curve(e1_pts[i]));
            assert!(sw_e2.is_on_curve(e2_pts[i]));
            for j in 0..sw_pts.len() {
                let sum0 = sw_e0.add(sw_pts[i], sw_pts[j], &mut c);
                let sum1 = sw_e1.add(e1_pts[i], e1_pts[j], &mut c);
                let sum2 = sw_e2.add(e2_pts[i], e2_pts[j], &mut c);
                assert_eq!(phi0.eval(sum0, &mut c), sum1);
                assert_eq!(phi1.eval(sum1, &mut c), sum2);
            }
        }
    }

    #[test]
    fn mitm_parity_and_homomorphism_p131071() {
        let spec = default_specs()[0];
        let bundle = CurveBundle::build(spec);
        let (s3, targets) = bundle.sample_smooth_set_and_targets(2_026_122_010, 0, 32);
        bundle.verify_s3_homomorphisms(&s3);
        let outcomes = run_all_arms(&bundle, &s3, &targets);
        assert_eq!(outcomes.len(), 5);
        for o in &outcomes[1..] {
            assert_eq!(o.counter.group_ops, outcomes[0].counter.group_ops);
            assert_eq!(o.hits, outcomes[0].hits);
            assert_eq!(o.decomps, outcomes[0].decomps);
        }
    }
}
