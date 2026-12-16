//! Characteristic-two specialization of the chart on the Certicom field.
use super::{BigUint, Net, NetField};
use cryptanalysis_suite::binary_ecc::{
    curve::{point_double, point_neg, scalar_mul, BinaryCurve, BinaryPoint},
    F2mElement, IrreduciblePoly,
};
use cryptanalysis_suite::cryptanalysis::ecc2k130_index_calculus;
use cryptanalysis_suite::ecc::certicom;

#[derive(Clone)]
struct Element<'a> {
    value: F2mElement,
    polynomial: &'a IrreduciblePoly,
}

impl NetField for Element<'_> {
    fn cast_integer(&self, n: &BigUint) -> Self {
        let m = self.polynomial.degree;
        let value = if !n.bit(0) {
            F2mElement::zero(m)
        } else {
            F2mElement::one(m)
        };
        Self {
            value,
            polynomial: self.polynomial,
        }
    }

    fn add(&self, rhs: &Self) -> Self {
        Self {
            value: self.value.add(&rhs.value),
            polynomial: self.polynomial,
        }
    }

    fn sub(&self, rhs: &Self) -> Self {
        self.add(rhs)
    }

    fn mul(&self, rhs: &Self) -> Self {
        Self {
            value: self.value.mul(&rhs.value, self.polynomial),
            polynomial: self.polynomial,
        }
    }

    fn neg(&self) -> Self {
        self.clone()
    }

    fn inverse(&self) -> Option<Self> {
        Some(Self {
            value: self.value.flt_inverse(self.polynomial)?,
            polynomial: self.polynomial,
        })
    }

    fn pow(&self, exponent: &BigUint) -> Self {
        let mut accumulator = self.cast_integer(&1u8.into());
        for bit in (0..exponent.bits()).rev() {
            accumulator.value = accumulator.value.square(self.polynomial);
            if exponent.bit(bit) {
                accumulator = accumulator.mul(self);
            }
        }
        accumulator
    }

    fn is_zero(&self) -> bool {
        self.value.is_zero()
    }
}

fn chart<'a>(curve: &'a BinaryCurve, target: &BinaryPoint) -> Option<Net<Element<'a>>> {
    let BinaryPoint::Affine { x, y } = &curve.generator else {
        return None;
    };
    let BinaryPoint::Affine {
        x: target_x,
        y: target_y,
    } = target
    else {
        return None;
    };
    if x.is_zero() || x == target_x || !curve.is_on_curve(target) {
        return None;
    }
    let wrap = |value: &F2mElement| Element {
        value: value.clone(),
        polynomial: &curve.irreducible,
    };
    let (x, y) = (wrap(x), wrap(y));
    // Translate P to the origin and subtract the tangent slope. In
    // characteristic two, a1=1, a3=0 and the vertical derivative is x(P).
    let slope = x.add(&y.mul(&x.inverse()?));
    let s = wrap(&curve.a)
        .add(&x)
        .add(&slope.mul(&slope.add(&slope.cast_integer(&1u8.into()))));
    let dx = wrap(target_x).sub(&x);
    let dy = wrap(target_y).sub(&y).sub(&slope.mul(&dx));
    Net::new(&x.cast_integer(&1u8.into()), &s, &x, &dx, &dy)
}

pub(super) fn check_public_fields() -> bool {
    let Ok(koblitz) = ecc2k130_index_calculus::curve() else {
        return false;
    };
    let Some((random, _)) = certicom::binary_challenge("ECC2-130") else {
        return false;
    };
    [koblitz.curve, random].iter().all(|curve| {
        let target = point_double(curve, &curve.generator);
        let Some(mut net) = chart(curve, &target) else {
            return false;
        };

        // Q=2P gives the zero at (2,-1) and at odd multiples thereof.
        let zero = net.entry((2.into(), (-1).into()));
        let regular_x = net
            .entry((1.into(), (-1).into()))
            .mul(&net.entry((3.into(), (-1).into())))
            .neg();
        let cuts = [BigUint::from(0u8), curve.order.clone()];
        if !verify_sphere(curve, &target, &mut net, &cuts) {
            return false;
        }
        zero.is_zero()
            && net.entry((6.into(), (-3).into())).is_zero()
            && !regular_x.is_zero()
            && !net.small_weight(2, -1, &cuts).is_zero()
            && net.small_weight(3, -1, &cuts).is_zero()
    })
}

fn verify_sphere(
    curve: &BinaryCurve,
    target: &BinaryPoint,
    net: &mut Net<Element<'_>>,
    cuts: &[BigUint],
) -> bool {
    let zero = net.row0[0].clone();
    let mut consistent = true;
    let mut evaluate = |i: i128| {
        let mut point = scalar_mul(curve, &curve.generator, &BigUint::from(i.unsigned_abs()));
        if i < 0 {
            point = point_neg(&point);
        }
        let weight = net.small_weight(i, -1, cuts);
        if weight.is_zero() == (point == *target) {
            consistent = false;
        }
        weight
    };
    let hit = super::witness(&mut evaluate, &zero, &[1, 5], 0, 4);
    consistent && hit == Some(2)
}

#[cfg(test)]
mod tests {
    #[test]
    fn evaluates_a_regularized_relation_on_both_binary_challenge_fields() {
        assert!(super::check_public_fields());
    }
}
