//! Exact rational enclosures for phase and Gaussian primitives. This small
//! oracle checks elementary-function accuracy independently of f64 doubling.
use num_bigint::BigInt;
use num_rational::BigRational as Rational;
use num_traits::{One, Signed, ToPrimitive, Zero};

fn integer(n: i64) -> Rational {
    Rational::from_integer(n.into())
}

fn error(bits: u32) -> Rational {
    Rational::new(BigInt::one(), BigInt::one() << bits)
}

#[derive(Clone, Debug)]
struct Interval {
    lo: Rational,
    hi: Rational,
}

impl Interval {
    fn new(a: Rational, b: Rational) -> Self {
        if a <= b {
            Self { lo: a, hi: b }
        } else {
            Self { lo: b, hi: a }
        }
    }

    fn width(&self) -> Rational {
        &self.hi - &self.lo
    }

    fn add(&self, rhs: &Self) -> Self {
        Self {
            lo: &self.lo + &rhs.lo,
            hi: &self.hi + &rhs.hi,
        }
    }

    fn neg(&self) -> Self {
        Self {
            lo: -&self.hi,
            hi: -&self.lo,
        }
    }

    fn scale(&self, q: &Rational) -> Self {
        Self::new(&self.lo * q, &self.hi * q)
    }

    fn multiply(&self, rhs: &Self) -> Self {
        let values = [
            &self.lo * &rhs.lo,
            &self.lo * &rhs.hi,
            &self.hi * &rhs.lo,
            &self.hi * &rhs.hi,
        ];
        Self {
            lo: values.iter().min().unwrap().clone(),
            hi: values.iter().max().unwrap().clone(),
        }
    }

    fn outward(&self, bits: u32) -> Self {
        let epsilon = error(bits);
        Self {
            lo: (&self.lo / &epsilon).floor() * &epsilon,
            hi: (&self.hi / &epsilon).ceil() * epsilon,
        }
    }

    fn contains(&self, q: &Rational) -> bool {
        self.lo <= *q && *q <= self.hi
    }
}

fn atan_reciprocal(n: i64, bits: u32) -> Interval {
    let x = integer(n).recip();
    let x2 = &x * &x;
    let mut power = x;
    let mut sum = Rational::zero();
    for j in 0.. {
        let next = &power / integer(2 * j + 1);
        if next.abs() <= error(bits) {
            return Interval::new(sum.clone(), sum + next);
        }
        sum += next;
        power *= -&x2;
    }
    unreachable!()
}

fn pi(bits: u32) -> Interval {
    atan_reciprocal(5, bits + 6)
        .scale(&integer(16))
        .add(&atan_reciprocal(239, bits + 6).scale(&integer(-4)))
}

/// Taylor series at 0 ≤ x ≤ 1, enclosed by consecutive partial sums.
fn exp_small(x: &Rational, bits: u32) -> Interval {
    let mut sum = Rational::one();
    let mut term = Rational::one();
    for j in 1.. {
        term *= -x / integer(j);
        if term.abs() <= error(bits) {
            return Interval::new(sum.clone(), sum + term);
        }
        sum += &term;
    }
    unreachable!()
}

fn exp_negative(x: &Rational, bits: u32) -> Interval {
    assert!(!x.is_negative());
    if x >= &integer(i64::from(bits) + 2) {
        return Interval::new(Rational::zero(), error(bits + 2));
    }
    let mut units = x.clone();
    let mut squarings = 0;
    while units > Rational::one() {
        units /= integer(2);
        squarings += 1;
    }
    let work = bits + squarings + 8;
    let mut enclosure = exp_small(&units, work).outward(work);
    for _ in 0..squarings {
        enclosure = enclosure.multiply(&enclosure).outward(work);
    }
    enclosure
}

fn gaussian(q: &Rational, bits: u32) -> Interval {
    assert!(!q.is_negative());
    if q >= &integer(i64::from(bits) + 2) {
        return Interval::new(Rational::zero(), error(bits + 2));
    }
    let x = pi(bits + bits.max(1).ilog2() + 8).scale(q);
    Interval {
        lo: exp_negative(&x.hi, bits + 3).lo,
        hi: exp_negative(&x.lo, bits + 3).hi,
    }
}

fn trig_series(x: &Rational, cosine: bool, bits: u32) -> Interval {
    let mut term = if cosine { Rational::one() } else { x.clone() };
    let negative_square = -x * x;
    let mut sum = Rational::zero();
    let mut n = if cosine { 0 } else { 1 };
    loop {
        if term.abs() <= error(bits) {
            return Interval::new(sum.clone(), sum + term);
        }
        sum += &term;
        term *= &negative_square / integer((n + 1) * (n + 2));
        n += 2;
    }
}

/// Enclose e^(2π i t) by reducing the phase to a nearest quarter turn.
fn phase(turns: &Rational, bits: u32) -> (Interval, Interval) {
    let quarter = (turns * integer(4) + integer(2).recip()).floor();
    let angle = pi(bits + 8).scale(&(turns * integer(2) - &quarter / integer(2)));
    let sin = Interval {
        lo: trig_series(&angle.lo, false, bits + 4).lo,
        hi: trig_series(&angle.hi, false, bits + 4).hi,
    };
    let min_abs = if angle.contains(&Rational::zero()) {
        Rational::zero()
    } else {
        angle.lo.abs().min(angle.hi.abs())
    };
    let max_abs = angle.lo.abs().max(angle.hi.abs());
    let cos = Interval {
        lo: trig_series(&max_abs, true, bits + 4).lo,
        hi: trig_series(&min_abs, true, bits + 4).hi,
    };
    let quadrant = ((quarter.to_integer() % 4i64 + 4i64) % 4i64)
        .to_u8()
        .unwrap();
    match quadrant {
        0 => (cos, sin),
        1 => (sin.neg(), cos),
        2 => (cos.neg(), sin.neg()),
        _ => (sin, cos.neg()),
    }
}

/// Independent rank-one Gaussian sum with a rational error enclosure. The
/// bound is deliberately conservative and only serves small reference cases.
fn gaussian_sum_1d(
    metric: &Rational,
    center: &Rational,
    quadratic: &Rational,
    linear: &Rational,
    constant: &Rational,
    bits: u32,
) -> Option<(Interval, Interval)> {
    if metric <= &Rational::zero() {
        return None;
    }
    let radius = metric.recip().ceil().to_u32()?.max(bits.checked_add(5)?);
    if radius > 2_048 {
        return None;
    }
    let extra = (2 * radius + 1).ilog2() + 8;
    let work = bits.checked_add(extra)?;
    let (mut real, mut imag) = (
        Interval::new(Rational::zero(), Rational::zero()),
        Interval::new(Rational::zero(), Rational::zero()),
    );
    let floor = center.floor();
    for relative in -i64::from(radius)..=i64::from(radius) {
        let z = &floor + integer(relative);
        let displacement = &z - center;
        let norm = metric * &displacement * &displacement;
        if norm >= integer(i64::from(work) + 2) {
            // The phase has modulus one, so either component is this small.
            let omitted = Interval::new(-error(work + 2), error(work + 2));
            real = real.add(&omitted);
            imag = imag.add(&omitted);
            continue;
        }
        let amplitude = gaussian(&norm, work);
        let turns = quadratic * &z * &z + linear * z + constant;
        let (cos, sin) = phase(&turns, work);
        real = real.add(&amplitude.multiply(&cos)).outward(work);
        imag = imag.add(&amplitude.multiply(&sin)).outward(work);
    }
    // In the omitted tails |z-center| >= radius. Since metric*radius >= 1,
    // exp(-π metric d²) <= 2^(-floor(d)), and each side contributes a series
    // bounded by 2^(1-radius).
    let tail = error(radius - 2);
    let tail = Interval::new(-&tail, tail);
    Some((real.add(&tail), imag.add(&tail)))
}

/// Check a floating-point diagnostic against a separate rational enclosure.
/// The envelope includes a small allowance for the f64 result and conversion.
pub(super) fn contains_quadratic_fixture(real: f64, imag: f64) -> bool {
    let fraction = |n: i64, d: i64| Rational::new(n.into(), d.into());
    let Some((re, im)) = gaussian_sum_1d(
        &fraction(1, 2),
        &fraction(3, 8),
        &fraction(1, 16),
        &fraction(1, 8),
        &fraction(1, 8),
        40,
    ) else {
        return false;
    };
    let pad = fraction(1, 1 << 36);
    let pad = Interval::new(-&pad, pad);
    let (Some(real), Some(imag)) = (Rational::from_float(real), Rational::from_float(imag)) else {
        return false;
    };
    re.width() < error(40)
        && im.width() < error(40)
        && re.add(&pad).contains(&real)
        && im.add(&pad).contains(&imag)
}

pub(super) fn check_fixture() -> bool {
    let zero = Rational::zero();
    let one = Rational::one();
    let bits = 80;
    let (real, imag) = phase(&Rational::new(1.into(), 4.into()), bits);
    let (cos, sin) = phase(&Rational::new(1.into(), 8.into()), bits);
    let identity = cos.multiply(&cos).add(&sin.multiply(&sin));
    let a = gaussian(&integer(1), bits);
    let b = gaussian(&integer(2), bits);
    let product = a.multiply(&a);
    let left = b.lo.clone().max(product.lo);
    let right = b.hi.clone().min(product.hi);
    real.contains(&zero)
        && imag.contains(&one)
        && real.width() < error(bits)
        && imag.width() < error(bits)
        && cos.width() < error(bits)
        && sin.width() < error(bits)
        && identity.contains(&one)
        && a.width() < error(bits)
        && b.width() < error(bits)
        && left <= right
}

#[cfg(test)]
mod tests {
    #[test]
    fn encloses_phase_and_gaussian_primitives_to_eighty_bits() {
        assert!(super::check_fixture());
    }
}
