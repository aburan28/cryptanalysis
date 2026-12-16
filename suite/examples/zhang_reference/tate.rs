//! Exact, truncated Tate lifts for the prime-field reference.
use super::{inverse, FieldElement};

#[derive(Clone, PartialEq, Debug)]
struct Series(Vec<FieldElement>);

impl Series {
    fn constant(value: &FieldElement, degree: usize) -> Self {
        let mut coefficients = vec![FieldElement::zero(value.modulus.clone()); degree + 1];
        coefficients[0] = value.clone();
        Self(coefficients)
    }

    fn integer(&self, value: i128) -> Self {
        let field = &self.0[0];
        let absolute = FieldElement::new(value.unsigned_abs().into(), field.modulus.clone());
        Self::constant(
            &if value < 0 { absolute.neg() } else { absolute },
            self.0.len() - 1,
        )
    }

    fn add(&self, rhs: &Self) -> Self {
        Self(self.0.iter().zip(&rhs.0).map(|(a, b)| a.add(b)).collect())
    }

    fn sub(&self, rhs: &Self) -> Self {
        Self(self.0.iter().zip(&rhs.0).map(|(a, b)| a.sub(b)).collect())
    }

    fn mul(&self, rhs: &Self) -> Self {
        let mut result = self.integer(0);
        for (i, a) in self.0.iter().enumerate().filter(|(_, a)| !a.is_zero()) {
            for (j, b) in rhs.0.iter().take(self.0.len() - i).enumerate() {
                result.0[i + j] = result.0[i + j].add(&a.mul(b));
            }
        }
        result
    }

    fn scale(&self, n: i128) -> Self {
        let coefficient = self.integer(n).0.remove(0);
        Self(self.0.iter().map(|value| value.mul(&coefficient)).collect())
    }

    fn pow(&self, mut exponent: usize) -> Self {
        let mut value = self.integer(1);
        let mut base = self.clone();
        while exponent != 0 {
            if exponent & 1 != 0 {
                value = value.mul(&base);
            }
            exponent >>= 1;
            if exponent != 0 {
                base = base.mul(&base);
            }
        }
        value
    }

    fn inverse(&self) -> Option<Self> {
        let leading = inverse(&self.0[0])?;
        let mut out = Self::constant(&leading, self.0.len() - 1);
        for k in 1..self.0.len() {
            let mut sum = self.0[0].sub(&self.0[0]);
            for i in 1..=k {
                sum = sum.add(&self.0[i].mul(&out.0[k - i]));
            }
            out.0[k] = leading.mul(&sum).neg();
        }
        Some(out)
    }
}

fn tate_coefficients(t: &Series) -> [Series; 2] {
    let mut a4 = t.integer(0);
    let mut a6 = t.integer(0);
    // The implicit lift works with t(0)=0. Terms beyond the precision vanish.
    for a in 1..t.0.len() {
        let n = a as i128;
        let numerator = n.pow(3) * (5 + 7 * n.pow(2));
        debug_assert_eq!(numerator % 12, 0);
        let power = t.pow(a);
        let geometric = power.mul(&power.integer(1).sub(&power).inverse().unwrap());
        a4 = a4.sub(&geometric.scale(5 * n.pow(3)));
        a6 = a6.sub(&geometric.scale(numerator / 12));
    }
    [a4, a6]
}

fn tate_point(u: &Series, t: &Series) -> Option<[Series; 2]> {
    let pole = u.integer(1).sub(u).inverse()?;
    let mut x = u.mul(&pole.pow(2));
    let mut y = u.pow(2).mul(&pole.pow(3));
    let u_inv = u.inverse()?;
    for k in 1..t.0.len() {
        let power = t.pow(k);
        let geometric = power.mul(&power.integer(1).sub(&power).inverse()?);
        let pos = u.pow(k);
        let neg = u_inv.pow(k);
        let n = k as i128;
        x = x.add(&geometric.mul(&pos.add(&neg).sub(&u.integer(2))).scale(n));
        let y_term = pos
            .scale(n * (n - 1) / 2)
            .sub(&neg.scale(n * (n + 1) / 2))
            .add(&u.integer(n));
        y = y.add(&geometric.mul(&y_term));
    }
    Some([x, y])
}

struct Family {
    coefficients: [Series; 5],
    gamma: Series,
    w: Series,
    r: Series,
    z: Series,
    t: Series,
}

impl Family {
    fn residual(&self) -> [Series; 5] {
        let [a1, a2, a3, a4, a6] = &self.coefficients;
        let Self {
            gamma, w, r, z, t, ..
        } = self;
        let [t4, t6] = tate_coefficients(t);
        [
            a1.add(&w.scale(2)).sub(gamma),
            a2.sub(&w.mul(a1)).add(&r.scale(3)).sub(&w.pow(2)),
            a3.add(&r.mul(a1)).add(&z.scale(2)),
            a4.sub(&w.mul(a3))
                .add(&r.mul(a2).scale(2))
                .sub(&z.add(&r.mul(w)).mul(a1))
                .add(&r.pow(2).scale(3))
                .sub(&w.mul(z).scale(2))
                .sub(&gamma.pow(4).mul(&t4)),
            a6.add(&r.mul(a4))
                .add(&r.pow(2).mul(a2))
                .add(&r.pow(3))
                .sub(&z.mul(a3))
                .sub(&r.mul(z).mul(a1))
                .sub(&z.pow(2))
                .sub(&gamma.pow(6).mul(&t6)),
        ]
    }

    fn lift(input: &[FieldElement; 5], degree: usize) -> Self {
        let zero = Series::constant(&FieldElement::zero(input[0].modulus.clone()), degree);
        let mut family = Self {
            coefficients: std::array::from_fn(|_| zero.clone()),
            gamma: zero.integer(1),
            w: zero.clone(),
            r: zero.clone(),
            z: zero.clone(),
            t: zero,
        };
        let one = family.gamma.0[0].clone();
        family.coefficients[0].0[0] = one.clone();
        if degree > 0 {
            family.coefficients[0].0[1] = input[0].sub(&one);
            for (series, value) in family.coefficients[1..4].iter_mut().zip(&input[1..4]) {
                series.0[1] = value.clone();
            }
            family.coefficients[4].0[1] = one.clone();
        }
        if degree > 1 {
            family.coefficients[4].0[2] = input[4].sub(&one);
        }

        // At S=0 the Jacobian is upper triangular with diagonal ±1.
        let c = |n: u8| FieldElement::new(n.into(), one.modulus.clone());
        for k in 1..=degree {
            let [e0, e1, e2, e3, e4] = family.residual().map(|s| s.0[k].clone());
            let t = e4.neg();
            let z = e3.add(&c(5).mul(&t));
            let r = e2.add(&c(2).mul(&z)).neg();
            let w = e1.add(&c(3).mul(&r));
            let gamma = e0.add(&c(2).mul(&w));
            family.t.0[k] = t;
            family.z.0[k] = z;
            family.r.0[k] = r;
            family.w.0[k] = w;
            family.gamma.0[k] = gamma;
        }
        family
    }

    fn branch(&self, input_x: &FieldElement, nodal_u: &FieldElement) -> Option<[Series; 3]> {
        let degree = self.t.0.len() - 1;
        let one = FieldElement::one(nodal_u.modulus.clone());
        let delta = one.sub(nodal_u);
        let nodal_x = nodal_u.mul(&inverse(&super::square(&delta))?);
        let jacobian = one.add(nodal_u).mul(&inverse(&super::pow(&delta, 3))?);
        let jacobian_inv = inverse(&jacobian)?;
        let mut x = Series::constant(&nodal_x, degree);
        if degree > 0 {
            x.0[1] = input_x.sub(&nodal_x);
        }
        let mut u = Series::constant(nodal_u, degree);
        for k in 1..=degree {
            let [tx, _] = tate_point(&u, &self.t)?;
            let actual = self.gamma.pow(2).mul(&tx).add(&self.r);
            u.0[k] = x.0[k].sub(&actual.0[k]).mul(&jacobian_inv);
        }
        let [tx, ty] = tate_point(&u, &self.t)?;
        let scaled_x = self.gamma.pow(2).mul(&tx);
        let actual_x = scaled_x.add(&self.r);
        let actual_y = self
            .gamma
            .pow(3)
            .mul(&ty)
            .add(&self.w.mul(&scaled_x))
            .add(&self.z);
        debug_assert_eq!(x, actual_x);
        Some([actual_x, actual_y, u])
    }
}

fn signed_pow(base: &Series, exponent: i64) -> Option<Series> {
    let magnitude = usize::try_from(exponent.unsigned_abs()).ok()?;
    if exponent < 0 {
        Some(base.inverse()?.pow(magnitude))
    } else {
        Some(base.pow(magnitude))
    }
}

/// The unit product in the Jacobi triple product, with the factor 1-Z
/// removed. All factors have constant coefficient one.
fn theta_unit(z: &Series, t: &Series) -> Option<Series> {
    let mut result = z.integer(1);
    let z_inv = z.inverse()?;
    for a in 1..t.0.len() {
        let power = t.pow(a);
        result = result
            .mul(&z.integer(1).sub(&power))
            .mul(&z.integer(1).sub(&power.mul(z)))
            .mul(&z.integer(1).sub(&power.mul(&z_inv)));
    }
    Some(result)
}

fn theta(z: &Series, t: &Series) -> Option<Series> {
    Some(z.integer(1).sub(z).mul(&theta_unit(z, t)?))
}

/// Evaluate Θ(Z^b,t)/Θ(Z,t) by cancelling the linear factor symbolically.
/// This stays defined even at Z=1.
fn theta_ratio(z: &Series, t: &Series, b: usize) -> Option<Series> {
    let mut geometric = z.integer(0);
    for _ in 0..b {
        geometric = geometric.mul(z).add(&z.integer(1));
    }
    Some(
        geometric
            .mul(&theta_unit(&z.pow(b), t)?)
            .mul(&theta_unit(z, t)?.inverse()?),
    )
}

// Integral signed-cone expansion of Λ(t)Θ(Z^b,t)/Θ(Z,t).
// Independent enumeration keeps the ν=0 reflection paired before evaluating Z.
fn cone_ratio(z: &Series, t: &Series, b: i64) -> Option<Series> {
    let precision = i64::try_from(t.0.len() - 1).ok()?;
    let triangular = |i: i64| i * (i - 1) / 2;
    let mut result = z.integer(0);
    let mut accumulate = |l: i64, nu: i64, k: i64, sign: i128| -> Option<()> {
        let degree = triangular(l) + triangular(nu + 1) + nu * k;
        if degree > precision {
            return Some(());
        }
        let parity = if (l + nu).rem_euclid(2) == 0 { 1 } else { -1 };
        let term = t.pow(degree as usize).mul(&signed_pow(z, b * l + k)?);
        result = result.add(&term.scale(sign * parity));
        Some(())
    };

    for j in 0..=precision + 1 {
        if triangular(-j) > precision {
            break;
        }
        for k in 0..b * (2 * j + 1) {
            accumulate(-j, 0, k, 1)?;
        }
    }
    for l in -(precision + 1)..=precision + 1 {
        let exponent_l = triangular(l);
        if exponent_l > precision {
            continue;
        }
        for nu in -(precision + 1)..=precision + 1 {
            if nu == 0 {
                continue;
            }
            let remaining = precision - exponent_l - triangular(nu + 1);
            if remaining < 0 {
                continue;
            }
            if nu > 0 {
                for k in 0..=remaining / nu {
                    accumulate(l, nu, k, 1)?;
                }
            } else {
                for k_abs in 1..=remaining / -nu {
                    accumulate(l, nu, -k_abs, -1)?;
                }
            }
        }
    }
    Some(result)
}

struct TateNet<'a> {
    u: &'a Series,
    v: &'a Series,
    t: &'a Series,
    scale: Series,
    anchor_u: Series,
    anchor_v: Series,
    anchor_uv: Series,
}

impl<'a> TateNet<'a> {
    fn new(u: &'a Series, v: &'a Series, family: &'a Family) -> Option<Self> {
        let t = &family.t;
        let mut lambda = t.integer(1);
        for a in 1..t.0.len() {
            lambda = lambda.mul(&t.integer(1).sub(&t.pow(a)).pow(3));
        }
        Some(Self {
            u,
            v,
            t,
            scale: family.gamma.mul(&lambda),
            anchor_u: theta(u, t)?,
            anchor_v: theta(v, t)?,
            anchor_uv: theta(&u.mul(v), t)?,
        })
    }

    fn factors(&self, i: i64, j: i64) -> Option<(Series, Series)> {
        let z = signed_pow(self.u, i)?.mul(&signed_pow(self.v, j)?);
        let d = i * i + j * j - i * j;
        let factor = signed_pow(&self.scale, d - 1)?
            .mul(&signed_pow(self.u, i * (i - 1) / 2)?)
            .mul(&signed_pow(self.v, j * (j - 1) / 2)?)
            .mul(&signed_pow(&self.anchor_u, -(i * i - i * j))?)
            .mul(&signed_pow(&self.anchor_v, -(j * j - i * j))?)
            .mul(&signed_pow(&self.anchor_uv, -(i * j))?);
        Some((z, factor))
    }

    fn entry(&self, i: i64, j: i64) -> Option<Series> {
        let (z, factor) = self.factors(i, j)?;
        Some(factor.mul(&theta(&z, self.t)?))
    }

    fn quotient(&self, i: i64, j: i64, b: usize) -> Option<Series> {
        let index = i64::try_from(b).ok()?;
        let (z, factor) = self.factors(i, j)?;
        let (_, multiple) = self.factors(i.checked_mul(index)?, j.checked_mul(index)?)?;
        Some(
            multiple
                .mul(&factor.inverse()?)
                .mul(&theta_ratio(&z, self.t, b)?),
        )
    }
}

fn check_net_formula(family: &Family, u: &Series, v: &Series) -> Option<bool> {
    let net = TateNet::new(u, v, family)?;
    let one = u.integer(1);
    let w = |i, j| net.entry(i, j);
    let quotient = net.quotient(1, -1, 3)?;
    let mut lambda = family.t.integer(1);
    for n in 1..family.t.0.len() {
        lambda = lambda.mul(&family.t.integer(1).sub(&family.t.pow(n)).pow(3));
    }
    // Compare the signed form against the triple product for an ordinary
    // argument and at Z=1, where a raw theta quotient would divide by zero.
    for z in [u.mul(&v.inverse()?), one.clone()] {
        if cone_ratio(&z, &family.t, 3)? != lambda.mul(&theta_ratio(&z, &family.t, 3)?) {
            return Some(false);
        }
    }
    // A Ward identity, with normalized anchors at (1,0), (0,1), (1,1).
    let lhs = w(3, 2)?.mul(&w(1, 0)?).mul(&w(1, 0)?.pow(2));
    let rhs = w(3, 1)?
        .mul(&w(1, 1)?)
        .mul(&w(1, 1)?.pow(2))
        .sub(&w(2, 1)?.mul(&w(0, 1)?).mul(&w(2, 1)?.pow(2)));
    Some(
        w(1, 0)? == one
            && w(0, 1)? == one
            && w(1, 1)? == one
            && lhs == rhs
            && w(1, -1)?.mul(&quotient) == w(3, -3)?
            && net.quotient(0, 0, 3)? == u.integer(3),
    )
}

/// Check both branches against the deformed curve equation coefficientwise.
pub(super) fn check_fixture() -> bool {
    let modulus = 47u8.into();
    let f = |n: u8| FieldElement::new(n.into(), num_bigint::BigUint::clone(&modulus));
    let input = [f(44), f(33), f(28), f(0), f(0)];
    let family = Family::lift(&input, 6);
    if family.t.0[1] != f(46)
        || family
            .residual()
            .iter()
            .any(|s| s.0.iter().any(|c| !c.is_zero()))
    {
        return false;
    }
    let u = f(2);
    let (Some([x, y, v]), Some([other_x, other_y, _])) = (
        family.branch(&f(26), &u),
        family.branch(&f(26), &inverse(&u).unwrap()),
    ) else {
        return false;
    };
    let Some([_, _, u]) = family.branch(&f(0), &f(3)) else {
        return false;
    };
    if check_net_formula(&family, &u, &v) != Some(true) {
        return false;
    }
    let [a1, a2, a3, a4, a6] = &family.coefficients;
    let trace = a1.mul(&x).add(a3);
    let lhs = y.pow(2).add(&trace.mul(&y));
    let rhs = x.pow(3).add(&a2.mul(&x.pow(2))).add(&a4.mul(&x)).add(a6);
    lhs == rhs && x == other_x && y != other_y && y.add(&other_y).add(&trace) == x.integer(0)
}

#[cfg(test)]
mod tests {
    #[test]
    fn lifts_both_tate_branches_through_degree_six() {
        assert!(super::check_fixture());
    }
}
