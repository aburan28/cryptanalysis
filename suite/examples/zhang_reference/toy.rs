//! Coordinate-only interface to the exhaustive odd-block reference.
use super::{prime, square, witness, BigUint, CurveParams, Net, Point};
use cryptanalysis_suite::highgenus::fp::is_prime_u64;

const MAX_ANNIHILATOR: u64 = 2_048;

fn least_order(curve: &CurveParams, p: &Point, mut multiple: u64) -> u64 {
    let mut factor = 2;
    let mut unfactored = multiple;
    while factor * factor <= unfactored {
        if unfactored.is_multiple_of(factor) {
            while unfactored.is_multiple_of(factor) {
                unfactored /= factor;
            }
            while multiple.is_multiple_of(factor)
                && p.scalar_mul(&(multiple / factor).into(), &curve.a_fe()) == Point::Infinity
            {
                multiple /= factor;
            }
        }
        factor += 1;
    }
    while unfactored > 1
        && multiple.is_multiple_of(unfactored)
        && p.scalar_mul(&(multiple / unfactored).into(), &curve.a_fe()) == Point::Infinity
    {
        multiple /= unfactored;
    }
    multiple
}

fn search_interval(net: &mut Net, cuts: &[BigUint], y: i128, lo: u64, hi: u64) -> Option<u64> {
    if hi < lo {
        return None;
    }
    let mut powers = Vec::new();
    let mut width = 1i128;
    while width <= i128::from(hi - lo) {
        powers.push(width);
        width *= 3;
    }
    let (lo, hi) = (i128::from(lo), i128::from(hi));
    let center = (lo + hi) / 2;
    let zero = net.row0[0].clone();
    let mut weights = |index| {
        if (lo..=hi).contains(&index) {
            net.small_weight(index, y, cuts)
        } else {
            zero.clone()
        }
    };
    (0..=powers.len() as u32)
        .find_map(|norm| witness(&mut weights, &zero, &powers, center, norm))
        .map(|index| index as u64)
}

fn solve(
    curve: &CurveParams,
    target: &Point,
    annihilator: u64,
) -> Result<(u64, Option<u64>), &'static str> {
    if annihilator == 0
        || annihilator > MAX_ANNIHILATOR
        || annihilator.is_multiple_of(2)
        || BigUint::from(annihilator) % &curve.p == BigUint::from(0u8)
    {
        return Err("M must be odd, coprime to p and at most 2048 for this exhaustive reference");
    }
    let p = curve.generator();
    let a = curve.a_fe();
    if !curve.is_on_curve(&p) || !curve.is_on_curve(target) {
        return Err("point is off the curve");
    }
    if p.scalar_mul(&annihilator.into(), &a) != Point::Infinity {
        return Err("M does not annihilate the base");
    }
    let twice = p.double(&a);
    if twice == p.neg() {
        return Ok((
            3,
            [(0, Point::Infinity), (1, p.clone()), (2, twice)]
                .into_iter()
                .find_map(|(k, point)| (point == *target).then_some(k)),
        ));
    }
    let mut order_net = prime::chart(curve, &p, &twice).ok_or("base cannot seed the net chart")?;
    let cuts = [0u8.into(), annihilator.into()];
    // Multiple periods may cancel on a sphere, so split the interval until
    // a query has a witness. The single-element interval {M} has nonzero weight.
    let period = find_period(&mut order_net, &cuts, 1, annihilator)
        .ok_or("the annihilator has no nonzero order weight")?;
    if p.scalar_mul(&period.into(), &a) != Point::Infinity {
        return Err("order weight produced a point that is not infinity");
    }
    let order = least_order(curve, &p, period);

    if target.scalar_mul(&annihilator.into(), &a) != Point::Infinity {
        return Ok((order, None));
    }
    let log = if *target == Point::Infinity {
        Some(0)
    } else if *target == p {
        Some(1)
    } else if *target == p.neg() {
        Some(order - 1)
    } else {
        let mut net = prime::chart(curve, &p, target).ok_or("target cannot seed the net chart")?;
        search_interval(&mut net, &cuts, -1, 0, order - 1)
    };
    if log.is_some_and(|k| p.scalar_mul(&k.into(), &a) != *target) {
        return Err("sphere witness failed the curve-group check");
    }
    Ok((order, log))
}

fn find_period(net: &mut Net, cuts: &[BigUint], lo: u64, hi: u64) -> Option<u64> {
    if let Some(period) = search_interval(net, cuts, 0, lo, hi) {
        return Some(period);
    }
    if lo == hi {
        return None;
    }
    let midpoint = lo + (hi - lo) / 2;
    find_period(net, cuts, lo, midpoint).or_else(|| find_period(net, cuts, midpoint + 1, hi))
}

pub(super) fn run(args: &[String]) -> Result<(), &'static str> {
    let values: Vec<u64> = args
        .iter()
        .map(|arg| arg.parse())
        .collect::<Result<_, _>>()
        .map_err(|_| "expected decimal integers")?;
    let &[p, a, b, px, py, qx, qy, m] = values.as_slice() else {
        return Err("usage: zhang_reference P A B PX PY QX QY M");
    };
    if p <= 3 || !is_prime_u64(p) || values[1..7].iter().any(|&v| v >= p) {
        return Err("P must be a prime above three and all coordinates and coefficients canonical");
    }
    let curve = CurveParams {
        name: "toy input",
        p: p.into(),
        a: a.into(),
        b: b.into(),
        gx: px.into(),
        gy: py.into(),
        n: m.into(),
        h: 1,
    };
    let field_a = curve.a_fe();
    if curve
        .fe(4u8.into())
        .mul(&square(&field_a).mul(&field_a))
        .add(
            &curve
                .fe(27u8.into())
                .mul(&square(&curve.fe(curve.b.clone()))),
        )
        .is_zero()
    {
        return Err("curve discriminant is zero");
    }
    let q = Point::Affine {
        x: curve.fe(qx.into()),
        y: curve.fe(qy.into()),
    };
    let (order, log) = solve(&curve, &q, m)?;
    match log {
        Some(k) => println!("order {order}, logarithm {k}"),
        None => println!("order {order}, no logarithm"),
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn recovers_order_and_log_from_f47_coordinates() {
        let (_, curve, q) = super::super::fixture();
        assert_eq!(solve(&curve, &q, 53), Ok((53, Some(17))));
        assert_eq!(solve(&curve, &q, 159), Ok((53, Some(17))));
        assert_eq!(solve(&curve, &q.neg(), 53), Ok((53, Some(36))));
        assert_eq!(solve(&curve, &q, 55), Err("M does not annihilate the base"));
    }

    #[test]
    fn reports_absence_in_the_same_odd_torsion() {
        let (a, b, (px, py), (qx, qy)) =
            cryptanalysis_suite::cryptanalysis::eds_net::find_full_torsion(1009, 7).unwrap();
        let curve = CurveParams {
            name: "full 7-torsion",
            p: 1009u16.into(),
            a: a.into(),
            b: b.into(),
            gx: px.into(),
            gy: py.into(),
            n: 7u8.into(),
            h: 1,
        };
        let q = Point::Affine {
            x: curve.fe(qx.into()),
            y: curve.fe(qy.into()),
        };
        assert_eq!(solve(&curve, &q, 7), Ok((7, None)));
    }
}
