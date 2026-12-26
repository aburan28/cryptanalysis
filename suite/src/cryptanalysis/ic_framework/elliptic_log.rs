//! # `elliptic-log`: certifying a lift relation numerically instead of exactly.
//!
//! [`super::lift_bounded`] decides a candidate lift relation
//! `c₁ P̂₁ + c₂ P̂₂ = R̂` in `Ê(Q)` with the **exact** rational group law.
//! That is the right answer and an expensive one: the coordinates of
//! `[c]P̂` are rationals whose numerator and denominator grow like
//! `c²·h(P̂)` bits, so the cost of the certificate grows quadratically in
//! the coefficient and linearly in the height of the lift.
//!
//! Over `C` the same curve is `C/Λ` and the group law is addition of
//! complex numbers, so the relation becomes a statement about one real
//! number:
//!
//! ```text
//!     c₁ u(P̂₁) + c₂ u(P̂₂) − u(R̂)  ∈  Λ
//! ```
//!
//! where `u` is the elliptic logarithm.  For points on the identity
//! component of `Ê(R)` every term is real and `Λ ∩ R = ω Z`, so the test
//! is "is the linear form a multiple of the real period".  The cost of
//! that test does not depend on `c₁, c₂` at all: it is three elliptic
//! logarithms, two small-integer multiplications and one reduction.
//!
//! ## What this module contains
//!
//! - [`Fx`], fixed-point real arithmetic: a real number is a [`BigInt`]
//!   scaled by `2^bits`, with addition, multiplication, division, square
//!   root and comparison.  Why not `f64`, measured rather than assumed:
//!   the fixtures here separate `2¹` (a near miss) from `0` (a true
//!   relation), which `f64` would in fact decide.  What `f64` cannot do
//!   is (i) go below about `2⁻⁵²`, so an acceptance can never be made
//!   more convincing and the precision ladder this lead's honesty rests
//!   on could not be run at all, and (ii) survive the heights lifting
//!   produces: `z(x)` is the difference of two quantities of order one
//!   and is itself of order `x^{−1/2}`, which for the several-hundred-bit
//!   coordinates in `the_elliptic_logarithm_is_additive_on_many_rational_points`
//!   is below `2⁻¹⁰⁰`; in `f64` that difference is rounding noise and
//!   additivity misses its `2⁻⁸⁰` tolerance outright, where the
//!   fixed-point path's worst residual is `2⁻¹⁵⁵`.
//! - [`agm`], the arithmetic-geometric mean, and [`incomplete_agm`], the
//!   Gauss transformation `∫₀^T dt/√((t²+a²)(t²+b²))`, from which both
//!   the real period and the elliptic logarithm follow.
//! - [`RealCurve`], the real period of `y² = x³ + A x + B` in both root
//!   cases and the elliptic logarithm of a rational point.
//! - [`certify`], the numerical certifier, and [`cost_row`], the measured
//!   comparison against the exact certifier on the same input.
//!
//! ## The analytic identities, derived
//!
//! Every formula below is derived rather than recalled, because the
//! factor-of-two conventions in the literature do not agree.  Write
//! `f(x) = x³ + Ax + B`, `ω = ∮ dx/(2y)` over the identity component.
//!
//! **Three real roots `e₁ > e₂ > e₃`.**  Substituting `x = e₁ + w²` in
//! `z(x) = ∫ₓ^∞ dt/(2√f)` gives
//! `z(x) = ∫_{w₀}^∞ dw/√((w²+A²)(w²+B²))` with `A² = e₁−e₂`,
//! `B² = e₁−e₃`, `w₀ = √(x−e₁)`.  Hence
//! `ω = 2 z(e₁) = π / AGM(√(e₁−e₃), √(e₁−e₂))`, which for `y² = x³ − x`
//! is `π / AGM(√2, 1) = 2.6220575542…`, the lemniscate constant
//! `Γ(1/4)²/(2√(2π))`.  (The value `5.2441151…` that tables list as the
//! "real period" of that curve is `2ω`: it is `∫_{E(R)} |ω|` and `E(R)`
//! has two components.)
//!
//! **One real root `e₁`.**  With `f = (x−e₁)((x−α)² + β²)`,
//! `α = −e₁/2`, the same substitution and then `v = w − M/w`,
//! `M = √(e₁−α)² + β²) = √(3e₁² + A)`, gives
//! `z(x) = ∫_{v₀}^∞ dv/√((v²+4M)(v²+2M+3e₁))`,
//! `v₀ = w₀ − M/w₀`, and `ω = 2π / AGM(2√M, √(2M+3e₁))`.
//!
//! **The incomplete integral.**  `s = (t² − ab)/(2t)` satisfies
//! `dt/√((t²+a²)(t²+b²)) = ½ ds/√((s²+a′²)(s²+b′²))` with
//! `a′ = (a+b)/2`, `b′ = √(ab)` — a two-line computation using
//! `s² + a′² = (t²+a²)(t²+b²)/(4t²)` and `s² + b′² = (t²+ab)²/(4t²)`.
//! Writing `I(T) = ∫₀^T dt/√((t²+a²)(t²+b²))` and unrolling `n` times,
//!
//! ```text
//!     I(T) = (π/4M) Σ_{k<n} 2^{-k} sgn(T_k)  +  2^{-n} I_n(T_n),
//! ```
//!
//! and once `a_n = b_n = M = AGM(a,b)` the remaining integral is
//! elementary, `I_n(T_n) = arctan(T_n/M)/M`.  So the whole elliptic
//! logarithm needs one `arctan`, one `π`, and otherwise only `+ − × ÷ √`.
//!
//! **The logarithm.**  `x = ℘(u)`, `y = ℘′(u)/2` for this model, and `℘`
//! decreases from `+∞` to `e₁` on `(0, ω/2)` where `℘′ < 0`.  So
//! `u(P) = z(x_P)` when `y_P < 0` and `ω − z(x_P)` when `y_P > 0`; the
//! sign of `y_P` is taken from the exact rational, never from the
//! fixed-point value.
//!
//! ## The threshold: **heuristic, not proved**
//!
//! The certifier accepts the relation when the linear form, reduced into
//! `[−ω/2, ω/2]`, is smaller in absolute value than
//!
//! ```text
//!     τ = 2^{-(bits − slack)},    slack = bits/4 + 16  (the default),
//! ```
//!
//! i.e. when the form is indistinguishable from zero *at the working
//! precision*.  **This is a numerical-error tolerance, not a
//! transcendence bound, and acceptance is therefore a heuristic
//! decision, not a proof.**  What would make it a proof is a lower bound
//! for a nonzero linear form in elliptic logarithms — David's theorem
//! (S. David, *Minorations de formes linéaires de logarithmes
//! elliptiques*, Mém. SMF 62, 1995), which bounds
//! `log|Λ| > −C(E) D^{2n+2} (log B + C′)(log log B + C″)^{n+2}` with an
//! effective but enormous `C(E)`.  **This module does not evaluate that
//! bound and does not implement it.**  From the shape of the constant —
//! the published versions carry factors around `10^{20}` to `10^{50}`
//! even for curves of this size — a proved threshold would be smaller
//! than `2^{-10^{20}}`, so a *proved* acceptance would need a working
//! precision no machine will ever hold; that figure is an
//! order-of-magnitude statement, not a computed one.  That is the honest
//! state of this lead: the numerical test is
//!
//! - **sound as a rejecter**, up to the (empirically validated, not
//!   rigorously bounded) accuracy of the arithmetic: a form far above `τ`
//!   is a relation that does not hold; and
//! - **heuristic as an accepter**: a form below `τ` is a relation that
//!   *probably* holds, and the exact certifier is what settles it.
//!
//! The useful deployment is therefore as a **pre-filter** in front of
//! [`super::lift_bounded`]'s exact check, and [`cost_row`] measures
//! exactly that trade: what one numerical decision costs against what one
//! exact decision costs, on the same input, at the same `m`.
//!
//! ## What the measurement says
//!
//! `numerical_certification_costs_less_than_exact_certification` on the
//! planted fixture `y² = x³ − 4x + 1`, `P̂₁ = (3,4)`, `P̂₂ = (20,89)`,
//! target `P̂₁ + (m−1)P̂₂`, minimum of 32 repetitions each (the minimum,
//! not the mean: a four-core container shared with other builds, where a
//! competing process can only inflate a sample).  These are the numbers
//! `cargo test -j 2 --lib elliptic_log -- --nocapture` prints, so they
//! are an **unoptimized** build:
//!
//! ```text
//!   m   exact ns   numeric ns + roots/period ns = total ns   height bits
//!              (64 fractional bits)
//!   2     21 141     540 255    555 664   1 095 919                  7
//!   5  1 055 190     551 920    571 350   1 123 270                 89
//!   7  3 185 832     577 504    567 684   1 145 188                200
//!   9  7 374 504     652 769    548 349   1 201 118                358
//!              (192 fractional bits)
//!   2     21 073   1 065 658  2 843 515   3 909 173                  7
//!   9  7 378 549   1 172 716  2 808 135   3 980 851                358
//! ```
//!
//! An optimized build of the same module, measured the same way outside
//! the test harness, runs the numerical arm about eight times and the
//! exact arm about eleven times faster, and leaves the shape unchanged:
//! at 64 fractional bits, exact `1 908 ns` at
//! `m = 2` and `471 714 ns` at `m = 9` against a flat numerical total of
//! `137 781`–`151 020 ns`.  The crossover moves by one step, from
//! `m = 6` unoptimized to `m = 7` optimized (at 192 bits, `m = 8` to
//! `m = 9`); every conclusion below holds in both builds.
//!
//! Four things follow, and the last two are the lead's real result.
//!
//! 1. The numerical cost is **flat in `m`** (±10% across `m = 2..9`)
//!    while the exact cost grows by 349× over the same ladder, tracking
//!    the coordinate height, which goes from 7 to 358 bits.  The
//!    mechanism works as predicted.
//! 2. But the constant is large, and in [`super::lift_bounded`] it is
//!    paid **per candidate**: the lift curve is the curve through the
//!    three lifted points, so each cell has its own roots and its own
//!    period and `prepare` is not amortizable.  The crossover is
//!    therefore at `m = 6`–`7` at 64 fractional bits and `m = 8`–`9` at
//!    192, at the very top of the lead-sweep ladder (`m = 2..9`) — so
//!    over the range the protocol actually sweeps, exact certification
//!    is the cheaper of the two for most cells.
//! 3. And the exact certificate is not where the oracle's time goes.
//!    `confirm_at` reaches `holds_exactly` only for a cell that survives
//!    the reduction at `p` and at both auxiliary primes; the measured
//!    ≈723 cells per candidate are killed by that single-word sieve,
//!    which costs nanoseconds a cell, not by the certificate.  Replacing
//!    the certificate cannot move the per-candidate cost, and replacing
//!    the *sieve* with a numerical test costing hundreds of microseconds
//!    a cell would be five orders of magnitude worse.  So this module is
//!    **not** wired into the oracle.
//! 4. The place it could pay is a regime the oracle does not have today:
//!    one lift curve against many coefficient vectors, or coefficients
//!    well past `m = 9`, where the exact height makes certification
//!    rather than sieving the bottleneck.  That is a statement about
//!    where to look next, not a speed-up measured here.
//!
//! ## What is not implemented
//!
//! - No rigorous error analysis.  The accuracy claim rests on precision
//!   doubling and on checks against independent computations, not on
//!   interval arithmetic.  What those measure: the period agrees with an
//!   `f64` quadrature of the same integral to `6·10⁻¹⁵` relative on six
//!   curves in both root cases, the worst additivity residual over 108
//!   rational points of up to several hundred bits of height is `2⁻¹⁵⁵`
//!   at 160 fractional bits (about five bits of loss), and a true
//!   relation's reduced form tracks the working precision (`2⁻⁶⁴` at 64
//!   bits, `2⁻¹²⁸` at 128, `2⁻²⁵⁴` at 256).  That is evidence, not a
//!   bound.
//! - Points on the **bounded component** ("the egg", only possible when
//!   the discriminant is positive) have elliptic logarithm
//!   `ω₂/2 + real`, and deciding the relation then needs the component
//!   parity as well.  Such a point makes the certifier return
//!   [`Verdict::Undecided`] rather than guess; the exact certifier must
//!   take it.

use std::cmp::Ordering;
use std::collections::BTreeMap;
use std::ops::{Add, Div, Mul, Neg, Sub};
use std::sync::{Mutex, OnceLock};
use std::time::Instant;

use num_bigint::{BigInt, Sign};
use num_rational::BigRational;
use num_traits::{Signed, Zero};

use super::lift_bounded::{LiftZ, RatCurve, RatPt};

// ── fixed-point real arithmetic ────────────────────────────────────

/// A real number as a [`BigInt`] scaled by `2^bits`: the value is
/// `v / 2^bits`.
///
/// Mixing two precisions is a programming error and panics; use
/// [`Fx::round_to`] to move a value between precisions.  Multiplication,
/// division and square root truncate towards `−∞` in the last place, so
/// every operation is accurate to one unit in the last place and the
/// error of a composite computation is bounded only empirically (see the
/// module documentation).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Fx {
    bits: u32,
    v: BigInt,
}

impl Fx {
    /// The scale: the value represented is `self.raw() / 2^self.bits()`.
    pub fn bits(&self) -> u32 {
        self.bits
    }

    /// The scaled integer.
    pub fn raw(&self) -> &BigInt {
        &self.v
    }

    /// `0`.
    pub fn zero(bits: u32) -> Self {
        Self {
            bits,
            v: BigInt::zero(),
        }
    }

    /// An integer.
    pub fn from_i64(bits: u32, n: i64) -> Self {
        Self {
            bits,
            v: BigInt::from(n) << bits,
        }
    }

    /// `2^e`, for a signed exponent.
    pub fn pow2(bits: u32, e: i32) -> Self {
        let s = bits as i64 + e as i64;
        let v = if s >= 0 {
            BigInt::from(1) << (s as u64)
        } else {
            BigInt::zero()
        };
        Self { bits, v }
    }

    /// The nearest representable value to a rational, rounding towards
    /// `−∞`.
    pub fn from_rational(bits: u32, r: &BigRational) -> Self {
        let num = r.numer() << bits;
        Self {
            bits,
            v: num.div_floor_signed(r.denom()),
        }
    }

    /// The same real number at another precision.
    pub fn round_to(&self, bits: u32) -> Self {
        let v = match bits.cmp(&self.bits) {
            Ordering::Equal => self.v.clone(),
            Ordering::Greater => &self.v << (bits - self.bits),
            Ordering::Less => &self.v >> (self.bits - bits),
        };
        Self { bits, v }
    }

    /// Is this exactly zero?
    pub fn is_zero(&self) -> bool {
        self.v.is_zero()
    }

    /// Is this strictly negative?
    pub fn is_negative(&self) -> bool {
        self.v.sign() == Sign::Minus
    }

    /// `|self|`.
    pub fn abs(&self) -> Self {
        Self {
            bits: self.bits,
            v: self.v.abs(),
        }
    }

    /// `self / 2`.
    pub fn half(&self) -> Self {
        Self {
            bits: self.bits,
            v: &self.v >> 1u32,
        }
    }

    /// `self · n` for a small integer `n`.
    pub fn mul_i64(&self, n: i64) -> Self {
        Self {
            bits: self.bits,
            v: &self.v * BigInt::from(n),
        }
    }

    /// `self · n`.
    pub fn mul_int(&self, n: &BigInt) -> Self {
        Self {
            bits: self.bits,
            v: &self.v * n,
        }
    }

    /// `√self`, or `None` if `self < 0`.
    pub fn sqrt(&self) -> Option<Self> {
        if self.is_negative() {
            return None;
        }
        // √(v/2^b) = √(v·2^b)/2^b.
        let scaled = &self.v << self.bits;
        Some(Self {
            bits: self.bits,
            v: scaled.sqrt(),
        })
    }

    /// The nearest integer, rounding half away from zero.
    pub fn round(&self) -> BigInt {
        let half = BigInt::from(1) << (self.bits.saturating_sub(1));
        if self.is_negative() {
            -((-&self.v + &half) >> self.bits)
        } else {
            (&self.v + half) >> self.bits
        }
    }

    /// A `f64` approximation, for reports only.
    pub fn to_f64(&self) -> f64 {
        if self.v.is_zero() {
            return 0.0;
        }
        let neg = self.is_negative();
        let mag = self.v.abs();
        let nb = mag.bits() as i64;
        let shift = nb - 60;
        let m = if shift > 0 {
            mag >> (shift as u64)
        } else {
            mag << ((-shift) as u64)
        };
        let mantissa: f64 = i64::try_from(&m).map(|x| x as f64).unwrap_or(f64::NAN);
        let e = shift - self.bits as i64;
        let out = mantissa * (2.0f64).powi(e as i32);
        if neg {
            -out
        } else {
            out
        }
    }

    fn same(&self, other: &Self) {
        assert_eq!(
            self.bits, other.bits,
            "fixed-point operands at different precisions"
        );
    }
}

/// `a.div_floor(b)` for signed [`BigInt`], which `num-integer`'s
/// `div_floor` already provides; named apart so the intent at the call
/// site is "round towards `−∞`".
trait DivFloorSigned {
    fn div_floor_signed(&self, rhs: &BigInt) -> BigInt;
}

impl DivFloorSigned for BigInt {
    fn div_floor_signed(&self, rhs: &BigInt) -> BigInt {
        num_integer::Integer::div_floor(self, rhs)
    }
}

impl Add for &Fx {
    type Output = Fx;
    fn add(self, rhs: Self) -> Fx {
        self.same(rhs);
        Fx {
            bits: self.bits,
            v: &self.v + &rhs.v,
        }
    }
}

impl Sub for &Fx {
    type Output = Fx;
    fn sub(self, rhs: Self) -> Fx {
        self.same(rhs);
        Fx {
            bits: self.bits,
            v: &self.v - &rhs.v,
        }
    }
}

impl Mul for &Fx {
    type Output = Fx;
    fn mul(self, rhs: Self) -> Fx {
        self.same(rhs);
        Fx {
            bits: self.bits,
            v: (&self.v * &rhs.v) >> self.bits,
        }
    }
}

impl Div for &Fx {
    type Output = Fx;
    /// Panics on division by zero; callers that can reach zero test for
    /// it first.
    fn div(self, rhs: Self) -> Fx {
        self.same(rhs);
        assert!(!rhs.v.is_zero(), "fixed-point division by zero");
        Fx {
            bits: self.bits,
            v: (&self.v << self.bits).div_floor_signed(&rhs.v),
        }
    }
}

impl Neg for &Fx {
    type Output = Fx;
    fn neg(self) -> Fx {
        Fx {
            bits: self.bits,
            v: -&self.v,
        }
    }
}

impl PartialOrd for Fx {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for Fx {
    fn cmp(&self, other: &Self) -> Ordering {
        self.same(other);
        self.v.cmp(&other.v)
    }
}

// ── transcendental helpers ─────────────────────────────────────────

/// `arctan(1/n)` by its alternating series, for the Machin formula.
fn atan_inv(bits: u32, n: u64) -> Fx {
    let n = BigInt::from(n);
    let n2 = &n * &n;
    let mut term = (BigInt::from(1) << bits).div_floor_signed(&n);
    let mut sum = term.clone();
    let mut k: u64 = 1;
    while !term.is_zero() {
        term = term.div_floor_signed(&n2);
        let t = term.div_floor_signed(&BigInt::from(2 * k + 1));
        if k % 2 == 1 {
            sum -= t;
        } else {
            sum += t;
        }
        k += 1;
    }
    Fx { bits, v: sum }
}

/// `π`, by Machin's formula `π = 16 arctan(1/5) − 4 arctan(1/239)`.
///
/// Computed with eight guard bits so the truncation of the two series
/// does not leak into the returned value's last place, and memoized per
/// precision: a certification asks for `π` several times and the series
/// is the one unbounded-length loop in the module.
pub fn pi(bits: u32) -> Fx {
    static CACHE: OnceLock<Mutex<BTreeMap<u32, Fx>>> = OnceLock::new();
    let cache = CACHE.get_or_init(|| Mutex::new(BTreeMap::new()));
    if let Ok(map) = cache.lock() {
        if let Some(v) = map.get(&bits) {
            return v.clone();
        }
    }
    let w = bits + 8;
    let p = (&atan_inv(w, 5).mul_i64(16) - &atan_inv(w, 239).mul_i64(4)).round_to(bits);
    if let Ok(mut map) = cache.lock() {
        map.insert(bits, p.clone());
    }
    p
}

/// `arctan(x)`.
///
/// Reduces by `arctan x = π/2 − arctan(1/x)` for `|x| > 1` and then by
/// the half-angle identity `arctan x = 2 arctan(x/(1+√(1+x²)))` until the
/// argument is below `2⁻⁸`, where the Taylor series gains sixteen bits a
/// term.
pub fn atan(x: &Fx) -> Fx {
    let bits = x.bits;
    if x.is_zero() {
        return Fx::zero(bits);
    }
    let one = Fx::from_i64(bits, 1);
    if x.abs() > one {
        let inner = atan(&(&one / x));
        let half_pi = pi(bits).half();
        return if x.is_negative() {
            &(-&half_pi) - &inner
        } else {
            &half_pi - &inner
        };
    }
    let neg = x.is_negative();
    let mut y = x.abs();
    let small = Fx::pow2(bits, -8);
    let mut halvings = 0u32;
    while y > small && halvings < 64 {
        let r = (&one + &(&y * &y)).sqrt().expect("1 + y² ≥ 0");
        y = &y / &(&one + &r);
        halvings += 1;
    }
    let y2 = &y * &y;
    let mut term = y.clone();
    let mut sum = y;
    let mut k: u64 = 1;
    loop {
        term = &(-&term) * &y2;
        let t = term.v.div_floor_signed(&BigInt::from(2 * k + 1));
        if t.is_zero() {
            break;
        }
        sum = &sum + &Fx { bits, v: t };
        k += 1;
        if k > 4 * bits as u64 + 16 {
            break;
        }
    }
    let out = sum.mul_i64(1i64 << halvings.min(62));
    if neg {
        -&out
    } else {
        out
    }
}

/// The arithmetic-geometric mean `AGM(a, b)` of two non-negative reals.
///
/// Returns `None` if either argument is negative.  The iteration stops
/// when the two sequences agree in every representable bit, or after 128
/// steps (convergence is quadratic, so 128 is unreachable for any
/// precision this crate can hold).
pub fn agm(a: &Fx, b: &Fx) -> Option<Fx> {
    if a.is_negative() || b.is_negative() {
        return None;
    }
    let (mut a, mut b) = (a.clone(), b.clone());
    for _ in 0..128 {
        if a == b {
            break;
        }
        let an = (&a + &b).half();
        let bn = (&a * &b).sqrt()?;
        if an == a && bn == b {
            break;
        }
        a = an;
        b = bn;
    }
    Some(a)
}

/// `∫₀^T dt / √((t² + a²)(t² + b²))` for `a, b > 0` and any real `T`,
/// by the Gauss transformation; see the module documentation for the
/// derivation.
///
/// Returns `None` if `a` or `b` is not positive.
pub fn incomplete_agm(t: &Fx, a: &Fx, b: &Fx) -> Option<Fx> {
    if a.is_zero() || b.is_zero() || a.is_negative() || b.is_negative() {
        return None;
    }
    let bits = t.bits;
    let m = agm(a, b)?;
    if m.is_zero() {
        return None;
    }
    let quarter_pi_over_m = &pi(bits).half().half() / &m;
    let mut acc = Fx::zero(bits);
    let mut scale = Fx::from_i64(bits, 1);
    let (mut a, mut b) = (a.clone(), b.clone());
    let mut t = t.clone();
    for _ in 0..128 {
        if t.is_zero() {
            // Iₙ(0) = 0: nothing is left to add.
            return Some(acc);
        }
        if a == b {
            break;
        }
        let step = &scale * &quarter_pi_over_m;
        if t.is_negative() {
            acc = &acc - &step;
        } else {
            acc = &acc + &step;
        }
        let ab = &a * &b;
        t = (&t - &(&ab / &t)).half();
        let an = (&a + &b).half();
        let bn = ab.sqrt()?;
        if an == a && bn == b {
            break;
        }
        a = an;
        b = bn;
        scale = scale.half();
        if scale.is_zero() {
            return Some(acc);
        }
    }
    let tail = &atan(&(&t / &m)) / &m;
    Some(&acc + &(&scale * &tail))
}

// ── the real curve ─────────────────────────────────────────────────

/// Which real-root picture `y² = x³ + A x + B` is in.
#[derive(Clone, Debug)]
pub enum RootCase {
    /// Positive discriminant: `e₁ > e₂ > e₃`, and `E(R)` has two
    /// components.
    ThreeReal {
        /// The largest root: the leftmost point of the identity component.
        e1: Fx,
        /// The middle root: the rightmost point of the bounded component.
        e2: Fx,
        /// The smallest root.
        e3: Fx,
    },
    /// Negative discriminant: one real root, `E(R)` connected.
    OneReal {
        /// The only real root.
        e1: Fx,
    },
}

/// Why an elliptic logarithm could not be computed.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum LogError {
    /// The point is on the bounded component; its logarithm is not real
    /// and this module does not track the component parity.
    OnBoundedComponent,
    /// The point's abscissa is within the precision tolerance of the
    /// largest root, so which component it is on cannot be decided at
    /// this precision.
    TooCloseToRoot,
    /// The fixed-point arithmetic failed (a negative square root or a
    /// degenerate mean), which means the precision is too low for this
    /// curve.
    PrecisionExhausted,
}

/// `y² = x³ + p x + q` over `R` at a fixed precision, with its real
/// roots and its real period.
#[derive(Clone, Debug)]
pub struct RealCurve {
    bits: u32,
    /// `x = X − shift`: the depression applied to the input curve's
    /// `x`, so a point `(x, y)` of the input curve is `(x + shift, y)`
    /// here.
    shift: BigRational,
    p: Fx,
    q: Fx,
    roots: RootCase,
    period: Fx,
}

impl RealCurve {
    /// Depress `y² = x³ + a₂x² + a₄x + a₆` to `y² = X³ + pX + q` with
    /// `X = x + a₂/3`, find its real roots to `bits` fractional bits and
    /// its real period.
    ///
    /// The root *case* is decided from the exact rational discriminant,
    /// never from the fixed-point one, so a curve near the discriminant
    /// locus is classified correctly however coarse `bits` is.  Returns
    /// an error for a singular curve.
    pub fn from_rat_curve(c: &RatCurve, bits: u32) -> Result<Self, String> {
        let three = BigRational::from_integer(BigInt::from(3));
        let shift = &c.a2 / &three;
        // p = a₄ − a₂²/3, q = a₆ − a₂a₄/3 + 2a₂³/27.
        let p_rat = &c.a4 - &(&c.a2 * &c.a2) / &three;
        let q_rat = &(&c.a6 - &(&c.a2 * &c.a4) / &three)
            + &(&(&c.a2 * &c.a2 * &c.a2) * &BigRational::new(BigInt::from(2), BigInt::from(27)));
        // Δ' = −4p³ − 27q², exactly.
        let disc = &(&p_rat * &p_rat * &p_rat * &BigRational::from_integer(BigInt::from(-4)))
            - &(&q_rat * &q_rat * &BigRational::from_integer(BigInt::from(27)));
        if disc.is_zero() {
            return Err("singular curve: the depressed cubic has a repeated root".into());
        }
        let p = Fx::from_rational(bits, &p_rat);
        let q = Fx::from_rational(bits, &q_rat);
        let roots = if disc.is_positive() {
            three_real_roots(&p, &q)?
        } else {
            one_real_root(&p, &q)?
        };
        let period = real_period(&roots, &p).ok_or_else(|| {
            format!("the real period is not computable at {bits} fractional bits")
        })?;
        Ok(Self {
            bits,
            shift,
            p,
            q,
            roots,
            period,
        })
    }

    /// The working precision in fractional bits.
    pub fn bits(&self) -> u32 {
        self.bits
    }

    /// The real period `ω`: the positive generator of `Λ ∩ R`.
    pub fn period(&self) -> &Fx {
        &self.period
    }

    /// The real roots of the depressed cubic.
    pub fn roots(&self) -> &RootCase {
        &self.roots
    }

    /// The depressed cubic's coefficients `(p, q)`.
    pub fn coefficients(&self) -> (&Fx, &Fx) {
        (&self.p, &self.q)
    }

    /// The largest real root.
    fn e1(&self) -> &Fx {
        match &self.roots {
            RootCase::ThreeReal { e1, .. } => e1,
            RootCase::OneReal { e1 } => e1,
        }
    }

    /// `z(x) = ∫ₓ^∞ dt/(2√f(t))` for a point on the identity component,
    /// in `(0, ω/2]`.
    fn half_log(&self, x: &Fx) -> Result<Fx, LogError> {
        let bits = self.bits;
        let e1 = self.e1();
        let d = x - e1;
        let tol = Fx::pow2(bits, -((bits / 2) as i32));
        if d.abs() <= tol && d.is_negative() {
            return Err(LogError::TooCloseToRoot);
        }
        if d.is_negative() {
            return Err(LogError::OnBoundedComponent);
        }
        let w0 = d.sqrt().ok_or(LogError::PrecisionExhausted)?;
        match &self.roots {
            RootCase::ThreeReal { e1, e2, e3 } => {
                let a = (e1 - e2).sqrt().ok_or(LogError::PrecisionExhausted)?;
                let b = (e1 - e3).sqrt().ok_or(LogError::PrecisionExhausted)?;
                let m = agm(&a, &b).ok_or(LogError::PrecisionExhausted)?;
                if m.is_zero() {
                    return Err(LogError::PrecisionExhausted);
                }
                let full = &pi(bits).half() / &m;
                let part = incomplete_agm(&w0, &a, &b).ok_or(LogError::PrecisionExhausted)?;
                Ok(&full - &part)
            }
            RootCase::OneReal { e1 } => {
                let mm = (&(e1 * e1).mul_i64(3) + &self.p)
                    .sqrt()
                    .ok_or(LogError::PrecisionExhausted)?;
                let a = mm.sqrt().ok_or(LogError::PrecisionExhausted)?.mul_i64(2);
                let b = (&mm.mul_i64(2) + &e1.mul_i64(3))
                    .sqrt()
                    .ok_or(LogError::PrecisionExhausted)?;
                let m = agm(&a, &b).ok_or(LogError::PrecisionExhausted)?;
                if m.is_zero() {
                    return Err(LogError::PrecisionExhausted);
                }
                let full = &pi(bits).half() / &m;
                if w0.is_zero() {
                    // The 2-torsion point: v₀ = −∞, z = ω/2.
                    return Ok(self.period.half());
                }
                let v0 = &w0 - &(&mm / &w0);
                let part = incomplete_agm(&v0, &a, &b).ok_or(LogError::PrecisionExhausted)?;
                Ok(&full - &part)
            }
        }
    }

    /// The elliptic logarithm of a rational point of the input curve, in
    /// `[0, ω)`; the identity has logarithm `0`.
    ///
    /// The sign of the ordinate is read from the exact rational, so the
    /// branch is never decided by a rounded value.
    pub fn elliptic_log(&self, pt: &RatPt) -> Result<Fx, LogError> {
        let Some((x, y)) = pt else {
            return Ok(Fx::zero(self.bits));
        };
        let xx = Fx::from_rational(self.bits, &(x + &self.shift));
        let z = self.half_log(&xx)?;
        if y.is_zero() || y.is_negative() {
            Ok(z)
        } else {
            Ok(&self.period - &z)
        }
    }

    /// `v` reduced into `[−ω/2, ω/2]`.
    pub fn reduce_mod_period(&self, v: &Fx) -> Fx {
        let n = (v / &self.period).round();
        v - &self.period.mul_int(&n)
    }
}

/// `X³ + pX + q` at `x`.
fn cubic(p: &Fx, q: &Fx, x: &Fx) -> Fx {
    &(&(&(x * x) * x) + &(p * x)) + q
}

/// A root of the cubic in `[lo, hi]`, where the cubic changes sign, to
/// the last representable bit.
///
/// Safeguarded Newton: each step is the Newton point when it stays
/// inside the bracket and the midpoint when it does not, so the bracket
/// always shrinks and the iteration cannot leave a simple root.  Pure
/// bisection would cost one cubic evaluation per bit of the answer,
/// which at 192 fractional bits dominates everything else the certifier
/// does; the fallback keeps that worst case while the common case takes
/// about `log₂ bits` steps.
fn bisect(p: &Fx, q: &Fx, lo: &Fx, hi: &Fx) -> Result<Fx, String> {
    let bits = p.bits;
    let (mut lo, mut hi) = (lo.clone(), hi.clone());
    let flo = cubic(p, q, &lo);
    if flo.is_zero() {
        return Ok(lo);
    }
    let fhi = cubic(p, q, &hi);
    if fhi.is_zero() {
        return Ok(hi);
    }
    if flo.is_negative() == fhi.is_negative() {
        return Err("bisection bracket does not change sign".into());
    }
    let lo_neg = flo.is_negative();
    let ulp = Fx::pow2(bits, -(bits as i32));
    let cap = (&hi - &lo).raw().bits() + 8;
    let mut x = (&lo + &hi).half();
    for _ in 0..cap {
        let f = cubic(p, q, &x);
        if f.is_zero() {
            return Ok(x);
        }
        if f.is_negative() == lo_neg {
            lo = x.clone();
        } else {
            hi = x.clone();
        }
        if &hi - &lo <= ulp {
            break;
        }
        // The Newton point, if the derivative is usable and it lands
        // strictly inside the new bracket; the midpoint otherwise.
        let d = &(&x * &x).mul_i64(3) + p;
        let next = if d.is_zero() {
            None
        } else {
            let n = &x - &(&f / &d);
            if n > lo && n < hi {
                Some(n)
            } else {
                None
            }
        };
        match next {
            Some(n) => {
                // A Newton step below one unit in the last place has
                // already converged: the next error is its square.
                let converged = (&n - &x).abs() <= ulp;
                x = n;
                if converged {
                    return Ok(x);
                }
            }
            None => x = (&lo + &hi).half(),
        }
    }
    Ok(lo)
}

/// A Cauchy bound: every real root of `X³ + pX + q` is in `[−R, R]`.
fn root_bound(p: &Fx, q: &Fx) -> Fx {
    let one = Fx::from_i64(p.bits, 1);
    let m = p.abs().max(q.abs());
    &one + &m
}

fn three_real_roots(p: &Fx, q: &Fx) -> Result<RootCase, String> {
    let bits = p.bits;
    // Three real roots force p < 0; the critical points are ±√(−p/3).
    let s = (&(-p) / &Fx::from_i64(bits, 3))
        .sqrt()
        .ok_or("three real roots but p ≥ 0")?;
    let r = root_bound(p, q);
    let e3 = bisect(p, q, &(-&r), &(-&s))?;
    let e2 = bisect(p, q, &(-&s), &s)?;
    let e1 = bisect(p, q, &s, &r)?;
    Ok(RootCase::ThreeReal { e1, e2, e3 })
}

fn one_real_root(p: &Fx, q: &Fx) -> Result<RootCase, String> {
    let bits = p.bits;
    let r = root_bound(p, q);
    if !p.is_negative() {
        // Monotone everywhere.
        return Ok(RootCase::OneReal {
            e1: bisect(p, q, &(-&r), &r)?,
        });
    }
    let s = (&(-p) / &Fx::from_i64(bits, 3))
        .sqrt()
        .ok_or("negative square root in the critical point")?;
    // The single real root is outside the critical interval.
    let e1 = if cubic(p, q, &s).is_negative() {
        bisect(p, q, &s, &r)?
    } else {
        bisect(p, q, &(-&r), &(-&s))?
    };
    Ok(RootCase::OneReal { e1 })
}

/// The real period from the roots: `π/AGM(√(e₁−e₃), √(e₁−e₂))` with
/// three real roots, `2π/AGM(2√M, √(2M+3e₁))`, `M = √(3e₁²+p)`, with one.
fn real_period(roots: &RootCase, p: &Fx) -> Option<Fx> {
    let bits = p.bits;
    match roots {
        RootCase::ThreeReal { e1, e2, e3 } => {
            let a = (e1 - e3).sqrt()?;
            let b = (e1 - e2).sqrt()?;
            let m = agm(&a, &b)?;
            if m.is_zero() {
                return None;
            }
            Some(&pi(bits) / &m)
        }
        RootCase::OneReal { e1 } => {
            let mm = (&(e1 * e1).mul_i64(3) + p).sqrt()?;
            let a = mm.sqrt()?.mul_i64(2);
            let b = (&mm.mul_i64(2) + &e1.mul_i64(3)).sqrt()?;
            let m = agm(&a, &b)?;
            if m.is_zero() {
                return None;
            }
            Some(&pi(bits).mul_i64(2) / &m)
        }
    }
}

// ── the certifier ──────────────────────────────────────────────────

/// What the numerical certifier concluded.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Verdict {
    /// The reduced linear form is below the threshold: the relation is
    /// accepted **heuristically** (see the module documentation).
    Holds,
    /// The reduced linear form is above the threshold: the relation does
    /// not hold.
    Fails,
    /// The certifier declines to decide, with the reason.
    Undecided(&'static str),
}

/// One numerical decision, with the numbers behind it.
#[derive(Clone, Debug)]
pub struct NumericCertificate {
    /// The working precision in fractional bits.
    pub bits: u32,
    /// The real period `ω`.
    pub period: Fx,
    /// `c₁u₁ + c₂u₂ − u_R`, before reduction.
    pub form: Fx,
    /// The same, reduced into `[−ω/2, ω/2]`.
    pub reduced: Fx,
    /// The acceptance threshold `τ`; heuristic, see the module docs.
    pub threshold: Fx,
    /// The verdict.
    pub verdict: Verdict,
}

impl NumericCertificate {
    /// `⌊log₂|reduced|⌋`, the separation this decision rests on, or
    /// `None` when the reduced form is exactly zero.
    pub fn log2_reduced(&self) -> Option<i64> {
        log2_of(&self.reduced)
    }

    /// `⌊log₂ τ⌋`.
    pub fn log2_threshold(&self) -> Option<i64> {
        log2_of(&self.threshold)
    }
}

/// `⌊log₂|v|⌋`, or `None` for zero.
pub fn log2_of(v: &Fx) -> Option<i64> {
    if v.is_zero() {
        return None;
    }
    Some(v.raw().abs().bits() as i64 - 1 - v.bits() as i64)
}

/// The default threshold exponent: a form below `2^{-(bits − slack)}`
/// counts as zero, with `slack = bits/4 + 16`.
pub fn default_slack_bits(bits: u32) -> u32 {
    bits / 4 + 16
}

/// The acceptance threshold `τ = 2^{-(bits − slack)}` at a precision.
///
/// At a precision below the slack the exponent is positive and `τ`
/// exceeds the period, so *every* form is accepted: that is the regime
/// the precision ladder exhibits, not a regime to use.
pub fn threshold_at(bits: u32) -> Fx {
    let e = default_slack_bits(bits) as i64 - bits as i64;
    Fx::pow2(bits, e.clamp(i32::MIN as i64, i32::MAX as i64) as i32)
}

/// Decide `c₁ P₁ + c₂ P₂ = R` numerically on a rational curve.
///
/// All three points must be on the identity component of `Ê(R)`; a point
/// on the bounded component yields [`Verdict::Undecided`].
pub fn certify(
    curve: &RatCurve,
    r: &RatPt,
    p1: &RatPt,
    p2: &RatPt,
    c1: i32,
    c2: i32,
    bits: u32,
) -> Result<NumericCertificate, String> {
    let rc = RealCurve::from_rat_curve(curve, bits)?;
    certify_on(&rc, r, p1, p2, c1, c2)
}

/// [`certify`] against an already-prepared [`RealCurve`], so a sweep over
/// many coefficient vectors pays for the roots and the period once.
pub fn certify_on(
    rc: &RealCurve,
    r: &RatPt,
    p1: &RatPt,
    p2: &RatPt,
    c1: i32,
    c2: i32,
) -> Result<NumericCertificate, String> {
    let bits = rc.bits();
    let threshold = threshold_at(bits);
    let mut logs = Vec::with_capacity(3);
    for pt in [r, p1, p2] {
        match rc.elliptic_log(pt) {
            Ok(u) => logs.push(u),
            Err(LogError::OnBoundedComponent) => {
                return Ok(NumericCertificate {
                    bits,
                    period: rc.period().clone(),
                    form: Fx::zero(bits),
                    reduced: Fx::zero(bits),
                    threshold,
                    verdict: Verdict::Undecided("a point is on the bounded component"),
                })
            }
            Err(LogError::TooCloseToRoot) => {
                return Ok(NumericCertificate {
                    bits,
                    period: rc.period().clone(),
                    form: Fx::zero(bits),
                    reduced: Fx::zero(bits),
                    threshold,
                    verdict: Verdict::Undecided("an abscissa is within tolerance of a root"),
                })
            }
            Err(LogError::PrecisionExhausted) => {
                return Ok(NumericCertificate {
                    bits,
                    period: rc.period().clone(),
                    form: Fx::zero(bits),
                    reduced: Fx::zero(bits),
                    threshold,
                    verdict: Verdict::Undecided("the precision is exhausted"),
                })
            }
        }
    }
    let form = &(&logs[1].mul_i64(c1 as i64) + &logs[2].mul_i64(c2 as i64)) - &logs[0];
    let reduced = rc.reduce_mod_period(&form);
    let verdict = if reduced.abs() < threshold {
        Verdict::Holds
    } else {
        Verdict::Fails
    };
    Ok(NumericCertificate {
        bits,
        period: rc.period().clone(),
        form,
        reduced,
        threshold,
        verdict,
    })
}

/// [`certify`] for an integral lift triple `[R̂, P̂₁, P̂₂]`, the shape
/// [`super::lift_bounded`] produces.
pub fn certify_lift(
    lifts: &[LiftZ; 3],
    c1: i32,
    c2: i32,
    bits: u32,
) -> Result<NumericCertificate, String> {
    let curve = RatCurve::through(lifts).ok_or("the lift triple spans no nonsingular curve")?;
    certify(
        &curve,
        &RatCurve::point(lifts[0]),
        &RatCurve::point(lifts[1]),
        &RatCurve::point(lifts[2]),
        c1,
        c2,
        bits,
    )
}

// ── the exact certifier, for comparison ────────────────────────────

/// `c₁P₁ + c₂P₂ = R` exactly in `Ê(Q)`: the decision
/// [`super::lift_bounded`] makes, factored out here so the two
/// certifiers can be timed on identical input.
pub fn holds_exactly(
    curve: &RatCurve,
    r: &RatPt,
    p1: &RatPt,
    p2: &RatPt,
    c1: i32,
    c2: i32,
) -> bool {
    let s = curve.add(&curve.mul(p1, c1), &curve.mul(p2, c2));
    &s == r
}

/// The bit length of the largest numerator or denominator in a rational
/// point: the height of the exact arithmetic, and the reason its cost
/// grows with the coefficients.
pub fn point_bits(pt: &RatPt) -> u64 {
    match pt {
        None => 0,
        Some((x, y)) => [x.numer(), x.denom(), y.numer(), y.denom()]
            .iter()
            .map(|n| n.bits())
            .max()
            .unwrap_or(0),
    }
}

/// One row of the cost comparison: the same decision, taken both ways.
#[derive(Clone, Debug)]
pub struct CostRow {
    /// What the row is.
    pub label: String,
    /// The coefficient vector.
    pub coefficients: (i32, i32),
    /// `|c₁| + |c₂|`, the lead-sweep ladder's `m`.
    pub m: u32,
    /// Working precision of the numerical arm.
    pub bits: u32,
    /// Nanoseconds for one exact decision, averaged over `reps`.
    pub exact_ns: u128,
    /// Nanoseconds for one numerical decision, averaged over `reps`,
    /// with the curve's roots and period prepared once (the shape a
    /// sweep over coefficient vectors has).
    pub numeric_ns: u128,
    /// Nanoseconds to prepare the roots and the period once.
    pub prepare_ns: u128,
    /// The largest coordinate height the exact arm had to carry, in
    /// bits.
    pub exact_height_bits: u64,
    /// The exact decision.
    pub exact: bool,
    /// The numerical decision.
    pub numeric: Verdict,
    /// `log₂` of the reduced linear form the numerical decision rested
    /// on.
    pub log2_reduced: Option<i64>,
}

impl CostRow {
    /// What one candidate costs numerically: the roots and the period
    /// **plus** the decision.
    ///
    /// In [`super::lift_bounded`] the lift curve is built through the
    /// three lifted points, so every candidate cell has its own curve
    /// and `prepare_ns` is paid per candidate, not once.  Only a sweep
    /// of many coefficient vectors over one fixed curve could amortize
    /// it, and the oracle does not have that shape.
    pub fn numeric_total_ns(&self) -> u128 {
        self.prepare_ns + self.numeric_ns
    }

    /// Do the two certifiers agree?  An [`Verdict::Undecided`] row
    /// agrees with nothing.
    pub fn agrees(&self) -> bool {
        match self.numeric {
            Verdict::Holds => self.exact,
            Verdict::Fails => !self.exact,
            Verdict::Undecided(_) => false,
        }
    }
}

/// Time both certifiers on one input.
///
/// `reps` repetitions of each decision are timed and the mean reported;
/// wall time is a practicality note, not the metric, and the row also
/// carries the coordinate height the exact arm had to carry, which is
/// what actually drives the difference.
pub fn cost_row(
    label: &str,
    curve: &RatCurve,
    r: &RatPt,
    p1: &RatPt,
    p2: &RatPt,
    c1: i32,
    c2: i32,
    bits: u32,
    reps: u32,
) -> Result<CostRow, String> {
    let reps = reps.max(1);

    // The minimum over repetitions, not the mean: these runs share a
    // machine with other work, and the minimum is the one statistic that
    // a competing process can only inflate.
    let mut exact = false;
    let mut exact_ns = u128::MAX;
    for _ in 0..reps {
        let t = Instant::now();
        exact = holds_exactly(curve, r, p1, p2, c1, c2);
        exact_ns = exact_ns.min(t.elapsed().as_nanos());
    }

    let height = point_bits(&curve.mul(p1, c1)).max(point_bits(&curve.mul(p2, c2)));

    let mut prepare_ns = u128::MAX;
    let mut rc = RealCurve::from_rat_curve(curve, bits)?;
    for _ in 0..reps {
        let t = Instant::now();
        rc = RealCurve::from_rat_curve(curve, bits)?;
        prepare_ns = prepare_ns.min(t.elapsed().as_nanos());
    }

    let mut numeric_ns = u128::MAX;
    let mut cert = certify_on(&rc, r, p1, p2, c1, c2)?;
    for _ in 0..reps {
        let t = Instant::now();
        cert = certify_on(&rc, r, p1, p2, c1, c2)?;
        numeric_ns = numeric_ns.min(t.elapsed().as_nanos());
    }

    Ok(CostRow {
        label: label.to_string(),
        coefficients: (c1, c2),
        m: c1.unsigned_abs() + c2.unsigned_abs(),
        bits,
        exact_ns,
        numeric_ns,
        prepare_ns,
        exact_height_bits: height,
        exact,
        numeric: cert.verdict.clone(),
        log2_reduced: cert.log2_reduced(),
    })
}

/// A plain-text table of cost rows, for a run report.
pub fn render_cost_table(rows: &[CostRow]) -> String {
    let mut s = String::new();
    s.push_str(
        "label                     c1  c2   m  bits   exact ns  numeric ns  prep ns  num total  ht bits  exact  numeric       log2|form|\n",
    );
    for r in rows {
        let verdict = match &r.numeric {
            Verdict::Holds => "holds".to_string(),
            Verdict::Fails => "fails".to_string(),
            Verdict::Undecided(w) => format!("undecided({w})"),
        };
        let lg = match r.log2_reduced {
            None => "exactly 0".to_string(),
            Some(v) => format!("{v}"),
        };
        s.push_str(&format!(
            "{:<24} {:>3} {:>3} {:>3} {:>5} {:>10} {:>11} {:>8} {:>10} {:>8}  {:>5}  {:<13} {}\n",
            r.label,
            r.coefficients.0,
            r.coefficients.1,
            r.m,
            r.bits,
            r.exact_ns,
            r.numeric_ns,
            r.prepare_ns,
            r.numeric_total_ns(),
            r.exact_height_bits,
            r.exact,
            verdict,
            lg
        ));
    }
    s
}

#[cfg(test)]
#[path = "elliptic_log_tests.rs"]
mod tests;
