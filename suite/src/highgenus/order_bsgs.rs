//! Exact `#Jac(F_q)` beyond the point-counting cap: baby-step giant-step
//! in the Hasse–Weil interval, narrowed by the point counts that are cheap.
//!
//! Counting `#C(F_{q^d})` for every `d ≤ g` costs about `q^g` root
//! extractions; the first `j < g` counts cost only `q^j` and fix
//! `a_1, …, a_j` of `L(T) = Σ a_i T^i` (Newton's identities). Then
//! `#Jac = L(1) = Σ_{i ≤ j} a_i w_i + Σ_{j < i ≤ g} a_i w_i` with
//! `w_i = 1 + q^{g−i}` (`w_g = 1`) and `|a_i| ≤ C(2g, i)·q^{i/2}`, which
//! with the Hasse–Weil bounds `(√q ∓ 1)^{2g}` gives an interval `[lo, hi]`
//! that contains `#Jac`.
//!
//! In that interval: for random classes `D`, baby-step giant-step finds the
//! smallest multiple `m` of the running exponent bound `L` that kills `D`,
//! the exact order of `D` comes from the factorization of `m`, and `L`
//! grows to `lcm(L, ord D)`. Once a single multiple of `L` lies in
//! `[lo, hi]`, it is `#Jac`: `L` divides the exponent, hence `#Jac`, and
//! `#Jac ∈ [lo, hi]`. A group whose exponent is small against the interval
//! (a split or supersingular Jacobian, say) leaves several multiples and the
//! search reports them instead of guessing.
//!
//! The baby steps are stored by their 64-bit hash only (a hit is checked by
//! a scalar multiplication), so memory is about 16 bytes per step.
//! `[pcc:unverified]`.

use std::collections::HashMap;

use num_bigint::{BigInt, BigUint};
use num_integer::Integer;
use num_traits::{One, ToPrimitive, Zero};

use super::JacobianGroup;

/// `C(n, k)`.
fn binom(n: u32, k: u32) -> BigUint {
    let mut r = BigUint::one();
    for i in 0..k {
        r = r * (n - i) / (i + 1);
    }
    r
}

/// `⌈√x⌉`.
fn ceil_sqrt(x: &BigUint) -> BigUint {
    let s = x.sqrt();
    if &s * &s == *x {
        s
    } else {
        s + 1u32
    }
}

/// `a_1..a_j` of `L(T)` from `N_1..N_j` (`a_0 = 1` first).
pub fn leading_l_coefficients(q: &BigUint, counts: &[BigUint]) -> Option<Vec<BigInt>> {
    let j = counts.len();
    let qi = BigInt::from(q.clone());
    let s: Vec<BigInt> = (1..=j)
        .map(|k| qi.pow(k as u32) + 1 - BigInt::from(counts[k - 1].clone()))
        .collect();
    let mut a = vec![BigInt::one()];
    for k in 1..=j {
        let mut acc = BigInt::zero();
        for i in 1..=k {
            acc += &s[i - 1] * &a[k - i];
        }
        let (quo, r) = (-acc).div_rem(&BigInt::from(k));
        if !r.is_zero() {
            return None;
        }
        a.push(quo);
    }
    Some(a)
}

/// An interval `[lo, hi]` containing `#Jac(F_q)` of a genus-`g` curve with
/// `#C(F_{q^d}) = counts[d − 1]` for `d ≤ counts.len() < g`; `None` when
/// the counts are not those of a curve.
pub fn order_interval(q: &BigUint, g: u32, counts: &[BigUint]) -> Option<(BigUint, BigUint)> {
    // Hasse–Weil: (√q ± 1)^{2g} = A ± B√q.
    let mut a_sum = BigUint::zero();
    let mut b_sum = BigUint::zero();
    for k in 0..=2 * g {
        let c = binom(2 * g, k);
        if k % 2 == 0 {
            a_sum += c * q.pow((2 * g - k) / 2);
        } else {
            b_sum += c * q.pow((2 * g - k - 1) / 2);
        }
    }
    let delta = (&b_sum * &b_sum * q).sqrt();
    let mut lo = BigInt::from(&a_sum - &delta);
    let mut hi = BigInt::from(&a_sum + &delta);
    if !counts.is_empty() {
        let a = leading_l_coefficients(q, counts)?;
        let j = counts.len() as u32;
        let qi = BigInt::from(q.clone());
        let w = |i: u32| -> BigInt {
            if i < g {
                qi.pow(g - i) + 1
            } else {
                BigInt::one()
            }
        };
        let mut known = BigInt::zero();
        for (i, ai) in a.iter().enumerate() {
            known += ai * w(i as u32);
        }
        let mut radius = BigInt::zero();
        for i in j + 1..=g {
            let half = if i % 2 == 0 {
                q.pow(i / 2)
            } else {
                q.pow(i / 2) * ceil_sqrt(q)
            };
            radius += BigInt::from(binom(2 * g, i) * half) * w(i);
        }
        lo = lo.max(&known - &radius);
        hi = hi.min(&known + &radius);
    }
    if lo > hi || hi < BigInt::one() {
        return None;
    }
    let lo = lo.max(BigInt::one());
    Some((lo.to_biguint()?, hi.to_biguint()?))
}

/// The width of [`order_interval`] once `j` counts are known, from the
/// coefficient bounds alone (no counts needed): `min(Hasse–Weil width,
/// 2·Σ_{j < i ≤ g} C(2g, i)·q^{i/2}·w_i)`.
pub fn predicted_width(q: &BigUint, g: u32, j: u32) -> BigUint {
    let mut b_sum = BigUint::zero();
    for k in (1..=2 * g).step_by(2) {
        b_sum += binom(2 * g, k) * q.pow((2 * g - k - 1) / 2);
    }
    let hw = 2u32 * (&b_sum * &b_sum * q).sqrt() + 1u32;
    if j == 0 {
        return hw;
    }
    let mut radius = BigUint::zero();
    for i in j + 1..=g {
        let half = if i % 2 == 0 {
            q.pow(i / 2)
        } else {
            q.pow(i / 2) * ceil_sqrt(q)
        };
        let w = if i < g {
            q.pow(g - i) + 1u32
        } else {
            BigUint::one()
        };
        radius += binom(2 * g, i) * half * w;
    }
    hw.min(2u32 * radius + 1u32)
}

/// Group operations of a baby-step giant-step search over `width + 1`
/// consecutive multiples (both phases).
pub fn bsgs_ops(width: &BigUint) -> BigUint {
    let s = ceil_sqrt(&(width + 1u32));
    &s + (width / &s) + 1u32
}

/// Result of [`order_by_bsgs`].
#[derive(Clone, Debug)]
pub struct BsgsOrder {
    /// `#Jac` (the only multiple of `exponent_lcm` in `[lo, hi]`).
    pub order: BigUint,
    pub lo: BigUint,
    pub hi: BigUint,
    /// `lcm` of the orders of the sampled classes.
    pub exponent_lcm: BigUint,
    /// Classes sampled.
    pub elements: usize,
    /// Additions, negations and doublings performed here (scalar
    /// multiplications counted as `2·bits`).
    pub group_ops: u64,
}

/// Why [`order_by_bsgs`] stopped without an order.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum BsgsFailure {
    /// Several multiples of the exponent bound remain in the interval.
    Ambiguous {
        exponent_lcm: BigUint,
        candidates: BigUint,
    },
    /// No multiple of the sampled orders lies in the interval (the
    /// interval or the group law is wrong).
    Empty,
    /// The interval is wider than `2^62` or an order could not be factored.
    Unsupported(&'static str),
    /// The operation budget ran out.
    Budget,
}

/// The smallest `t ∈ [t0, t0 + width]` with `t·e = 0`, by baby-step
/// giant-step; `ops` counts the group operations.
fn smallest_killer<G: JacobianGroup>(
    group: &G,
    e: &G::Elem,
    t0: &BigUint,
    width: u64,
    ops: &mut u64,
) -> Option<BigUint> {
    let s = ((width as f64 + 1.0).sqrt().ceil() as u64).max(1);
    // Baby steps j·e, j = 0..s−1, stored by hash.
    let mut table: HashMap<u64, Vec<u32>> = HashMap::with_capacity(s as usize);
    let mut cur = group.identity();
    for j in 0..s {
        if j > 0 && group.is_identity(&cur) {
            // ord(e) = j: the smallest multiple of j at least t0.
            let jb = BigUint::from(j);
            let t = t0.div_ceil(&jb) * &jb;
            return (t <= t0 + width).then_some(t);
        }
        table.entry(group.hash64(&cur)).or_default().push(j as u32);
        cur = group.add(&cur, e);
        *ops += 1;
    }
    // cur = s·e.
    let step = cur;
    let mut giant = group.scalar_mul(t0, e);
    *ops += 2 * t0.bits();
    let mut i = 0u64;
    while i * s <= width {
        // (t0 + i·s + j)·e = 0  ⟺  −giant = j·e.
        let target = group.neg(&giant);
        *ops += 1;
        if let Some(js) = table.get(&group.hash64(&target)) {
            let mut best: Option<u64> = None;
            for &j in js {
                let je = group.scalar_mul(&BigUint::from(j), e);
                *ops += 2 * 32;
                if je == target && best.is_none_or(|b| (j as u64) < b) {
                    best = Some(j as u64);
                }
            }
            if let Some(j) = best {
                let off = i * s + j;
                if off <= width {
                    return Some(t0 + off);
                }
            }
        }
        giant = group.add(&giant, &step);
        *ops += 1;
        i += 1;
    }
    None
}

/// The exact order of `d`, given a multiple `m` and the primes dividing it.
fn exact_order<G: JacobianGroup>(
    group: &G,
    d: &G::Elem,
    m: &BigUint,
    primes: &[BigUint],
    ops: &mut u64,
) -> BigUint {
    let mut n = m.clone();
    for p in primes {
        while (&n % p).is_zero() {
            let cand = &n / p;
            *ops += 2 * cand.bits();
            if group.is_identity(&group.scalar_mul(&cand, d)) {
                n = cand;
            } else {
                break;
            }
        }
    }
    n
}

/// `#Jac` in `[lo, hi]` by baby-step giant-step on up to `max_elements`
/// random classes from `sample`, within `max_ops` group operations;
/// `prime_factors` returns the distinct primes of an integer, or `None`
/// when it cannot factor it.
pub fn order_by_bsgs<G: JacobianGroup>(
    group: &G,
    lo: &BigUint,
    hi: &BigUint,
    mut sample: impl FnMut() -> G::Elem,
    prime_factors: impl Fn(&BigUint) -> Option<Vec<BigUint>>,
    max_elements: usize,
    max_ops: u64,
) -> Result<BsgsOrder, BsgsFailure> {
    let mut lcm = BigUint::one();
    let mut ops = 0u64;
    let candidates = |l: &BigUint| -> BigUint {
        let first = lo.div_ceil(l);
        let last = hi / l;
        if last >= first {
            last - first + 1u32
        } else {
            BigUint::zero()
        }
    };
    for elements in 1..=max_elements {
        let t0 = lo.div_ceil(&lcm);
        let t1 = hi / &lcm;
        if t1 < t0 {
            return Err(BsgsFailure::Empty);
        }
        let width = (&t1 - &t0)
            .to_u64()
            .filter(|&w| w < 1 << 62)
            .ok_or(BsgsFailure::Unsupported("interval wider than 2^62"))?;
        let predicted = bsgs_ops(&BigUint::from(width)).to_u64().unwrap_or(u64::MAX);
        if ops.saturating_add(predicted) > max_ops {
            return Err(BsgsFailure::Budget);
        }
        let d = sample();
        let e = group.scalar_mul(&lcm, &d);
        ops += 2 * lcm.bits();
        let Some(t) = smallest_killer(group, &e, &t0, width, &mut ops) else {
            return Err(BsgsFailure::Empty);
        };
        let m = &lcm * t;
        let primes = prime_factors(&m).ok_or(BsgsFailure::Unsupported(
            "a multiple of a class order could not be factored",
        ))?;
        let ord = exact_order(group, &d, &m, &primes, &mut ops);
        lcm = lcm.lcm(&ord);
        let c = candidates(&lcm);
        if c.is_zero() {
            return Err(BsgsFailure::Empty);
        }
        if c.is_one() {
            return Ok(BsgsOrder {
                order: lo.div_ceil(&lcm) * &lcm,
                lo: lo.clone(),
                hi: hi.clone(),
                exponent_lcm: lcm,
                elements,
                group_ops: ops,
            });
        }
    }
    Err(BsgsFailure::Ambiguous {
        candidates: candidates(&lcm),
        exponent_lcm: lcm,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::highgenus::cantor::HyperellipticCurve;
    use crate::highgenus::fp::Fp;
    use crate::highgenus::zeta::l_polynomial;
    use rand::rngs::StdRng;
    use rand::SeedableRng;

    fn primes_of(n: &BigUint) -> Option<Vec<BigUint>> {
        let mut rest = n.clone();
        let mut out = Vec::new();
        let mut p = BigUint::from(2u32);
        while &p * &p <= rest {
            if (&rest % &p).is_zero() {
                out.push(p.clone());
                while (&rest % &p).is_zero() {
                    rest /= &p;
                }
            }
            p += 1u32;
        }
        if rest > BigUint::one() {
            out.push(rest);
        }
        Some(out)
    }

    #[test]
    fn hasse_weil_interval_contains_counted_orders() {
        let mut rng = StdRng::seed_from_u64(1);
        for (p, g) in [(101u64, 2u32), (31, 3), (11, 4), (7, 5)] {
            let f = Fp::new(p).unwrap();
            for _ in 0..3 {
                let c = HyperellipticCurve::random(f, g, &mut rng).unwrap();
                let z = l_polynomial(&f, 2, &c.f, g, u128::MAX).unwrap();
                let q = BigUint::from(p);
                for j in 0..g as usize {
                    let (lo, hi) = order_interval(&q, g, &z.point_counts[..j]).unwrap();
                    assert!(
                        lo <= z.jacobian_order && z.jacobian_order <= hi,
                        "p {p} g {g} j {j}"
                    );
                    if j > 0 {
                        let (lo0, hi0) = order_interval(&q, g, &z.point_counts[..j - 1]).unwrap();
                        assert!(&hi - &lo <= &hi0 - &lo0);
                    }
                }
            }
        }
    }

    #[test]
    fn bsgs_recovers_counted_orders() {
        let mut rng = StdRng::seed_from_u64(2);
        let mut solved = 0;
        for (p, g) in [(1009u64, 2u32), (101, 3), (31, 4)] {
            let f = Fp::new(p).unwrap();
            for _ in 0..3 {
                let c = HyperellipticCurve::random(f, g, &mut rng).unwrap();
                let z = l_polynomial(&f, 2, &c.f, g, u128::MAX).unwrap();
                let q = BigUint::from(p);
                let (lo, hi) = order_interval(&q, g, &z.point_counts[..1]).unwrap();
                let mut r2 = StdRng::seed_from_u64(9);
                match order_by_bsgs(
                    &c,
                    &lo,
                    &hi,
                    || c.random_element(g as usize, &mut r2),
                    primes_of,
                    12,
                    u64::MAX,
                ) {
                    Ok(o) => {
                        assert_eq!(o.order, z.jacobian_order, "p {p} g {g}");
                        solved += 1;
                    }
                    Err(BsgsFailure::Ambiguous { .. }) => {}
                    Err(e) => panic!("{e:?} on p {p} g {g}"),
                }
            }
        }
        assert!(solved >= 6, "only {solved} of 9 orders unique");
    }
}
