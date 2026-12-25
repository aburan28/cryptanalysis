use crate::field::F;
use crate::split_cubic::split_generator;
use crate::{CubicAction, Error, FactorBase, MultiSignedRelation, Point, Result, SignedTerm};

/// Table-free two-summand oracle for a multiplicative subgroup base on
/// a full prime-order toy curve with a checked cubic action.
pub struct TorusRatioOracle<'a, const B: u32> {
    pub(crate) action: CubicAction<B>,
    pub(crate) projection: Vec<(usize, u64)>,
    base: &'a FactorBase<B>,
    degree: u32,
    ratios: Vec<Ratio>,
}

struct Ratio {
    t: u64,
    cubic: u64,
    quadratic: u64,
    linear: u64,
    constant: u64,
}

impl<'a, const B: u32> TorusRatioOracle<'a, B> {
    /// Validate the torus membership of every base column and retain
    /// just one ratio from each inverse pair. No pair sums are built.
    pub fn new(base: &'a FactorBase<B>, action: CubicAction<B>, degree: u32) -> Result<Self> {
        if !action.has_full_group()
            || !(3..=4096).contains(&degree)
            || degree % 3 != 0
            || (F::<B>::P - 1) % u64::from(degree) != 0
        {
            return Err(Error::Invalid(
                "ratio oracle requires a full prime-order split torus base",
            ));
        }
        if base
            .representatives()
            .iter()
            .any(|&p| F::<B>::pow(p.x(), u64::from(degree)) != 1)
        {
            return Err(Error::Invalid(
                "ratio oracle base column is outside the torus subgroup",
            ));
        }
        let projection = action.columns(base)?.projection;
        let step = split_generator::<B>(u64::from(degree))?;
        let b4 = F::<B>::mul(4, action.curve.coefficients().1);
        let mut ratios = Vec::with_capacity(degree as usize / 2 + 1);
        let occupancy = occupancy::<B>(base, degree as usize, step);
        let mut t = 1;
        for offset in 0..=degree as usize / 2 {
            if intersects_shift(&occupancy, degree as usize, offset) {
                let inverse_square = F::<B>::inv(F::<B>::sq(t));
                let sum = F::<B>::add(1, t);
                ratios.push(Ratio {
                    t,
                    cubic: F::<B>::mul(
                        F::<B>::sub(0, F::<B>::mul(F::<B>::add(t, t), sum)),
                        inverse_square,
                    ),
                    quadratic: F::<B>::mul(F::<B>::sq(F::<B>::sub(1, t)), inverse_square),
                    linear: F::<B>::mul(F::<B>::sub(0, F::<B>::mul(b4, sum)), inverse_square),
                    constant: F::<B>::mul(F::<B>::sub(0, b4), inverse_square),
                });
            }
            t = F::<B>::mul(t, step);
        }
        Ok(Self {
            action,
            projection,
            base,
            degree,
            ratios,
        })
    }

    /// Number of unordered ratio classes joining two lifted base columns.
    pub fn ratio_count(&self) -> usize {
        self.ratios.len()
    }

    pub(crate) fn matches(&self, base: &FactorBase<B>, order: u64, generator: Point) -> bool {
        self.action.order == order
            && self.action.generator == generator
            && base.curve() == self.base.curve()
            && base.representatives() == self.base.representatives()
    }

    /// Take the quartic gcd against the torus membership polynomial,
    /// then replay any candidate as a signed sum on the actual curve.
    pub fn decompose(&self, target: Point) -> Result<Option<MultiSignedRelation>> {
        if !self.action.curve.contains(Some(target)) {
            return Err(Error::Invalid("ratio target is off curve"));
        }
        let u = target.x();
        let uu = F::<B>::sq(u);
        for ratio in &self.ratios {
            let quartic = [
                F::<B>::mul(ratio.constant, u),
                ratio.linear,
                F::<B>::mul(ratio.quadratic, uu),
                F::<B>::mul(ratio.cubic, u),
            ];
            let gcd = membership_gcd::<B>(quartic, self.degree);
            if gcd.len == 2 {
                let x = F::<B>::mul(F::<B>::sub(0, gcd.c[0]), F::<B>::inv(gcd.c[1]));
                if let Some(row) = self.replay(x, ratio.t, target)? {
                    return Ok(Some(row));
                }
            } else if gcd.len > 2 {
                // All possible roots are already in the small signed base.
                // Verify every retained root, including repeated roots.
                for point in self.base.representatives() {
                    if gcd.eval::<B>(point.x()) == 0 {
                        if let Some(row) = self.replay(point.x(), ratio.t, target)? {
                            return Ok(Some(row));
                        }
                    }
                }
            }
        }
        Ok(None)
    }

    fn replay(&self, x: u64, t: u64, target: Point) -> Result<Option<MultiSignedRelation>> {
        let points = self.base.representatives();
        let (Ok(i), Ok(j)) = (
            points.binary_search_by_key(&x, |p| p.x()),
            points.binary_search_by_key(&F::<B>::mul(t, x), |p| p.x()),
        ) else {
            return Ok(None);
        };
        let curve = self.action.curve;
        for negative in [false, true] {
            let step = if negative {
                points[i]
            } else {
                curve.neg_inner(points[i])
            };
            if let Some(residual) = curve.add_inner(Some(target), Some(step)) {
                if residual.x() == points[j].x() {
                    return Ok(Some(MultiSignedRelation::new(&[
                        SignedTerm { index: i, negative },
                        SignedTerm {
                            index: j,
                            negative: residual.y() != points[j].y(),
                        },
                    ])?));
                }
            }
        }
        Ok(None)
    }
}

// Periodic occupancy lets a word-at-a-time intersection discard ratios
// with no two lifted columns before evaluating a quartic.
fn occupancy<const B: u32>(base: &FactorBase<B>, degree: usize, step: u64) -> Vec<u64> {
    let mut bits = vec![0u64; (2 * degree).div_ceil(64) + 1];
    let mut x = 1;
    for i in 0..degree {
        if base
            .representatives()
            .binary_search_by_key(&x, |p| p.x())
            .is_ok()
        {
            for bit in [i, i + degree] {
                bits[bit / 64] |= 1 << (bit % 64);
            }
        }
        x = F::<B>::mul(x, step);
    }
    bits
}

fn intersects_shift(bits: &[u64], degree: usize, offset: usize) -> bool {
    let word = offset / 64;
    let shift = offset % 64;
    (0..degree.div_ceil(64)).any(|i| {
        let here = bits[i + word] >> shift;
        let next = if shift == 0 {
            0
        } else {
            bits[i + word + 1] << (64 - shift)
        };
        let valid = (degree - 64 * i).min(64);
        let mask = u64::MAX >> (64 - valid);
        bits[i] & (here | next) & mask != 0
    })
}

/// Square a reduced polynomial modulo the monic quartic.
fn square_reduce<const B: u32>(a: [u64; 4], q: [u64; 4]) -> [u64; 4] {
    let mut product = [0; 7];
    for (i, &a_i) in a.iter().enumerate() {
        product[2 * i] = F::<B>::add(product[2 * i], F::<B>::sq(a_i));
        for (j, &a_j) in a.iter().enumerate().skip(i + 1) {
            let pair = F::<B>::mul(a_i, a_j);
            product[i + j] = F::<B>::add(product[i + j], F::<B>::add(pair, pair));
        }
    }
    for degree in (4..7).rev() {
        let lead = product[degree];
        for (j, &coeff) in q.iter().enumerate() {
            let i = degree - 4 + j;
            product[i] = F::<B>::sub(product[i], F::<B>::mul(lead, coeff));
        }
    }
    [product[0], product[1], product[2], product[3]]
}

#[derive(Clone, Copy)]
struct Poly {
    c: [u64; 5],
    len: usize,
}

impl Poly {
    fn new(c: [u64; 5]) -> Self {
        let len = c.iter().rposition(|&x| x != 0).map_or(0, |i| i + 1);
        Self { c, len }
    }

    fn eval<const B: u32>(&self, x: u64) -> u64 {
        self.c[..self.len].iter().rev().fold(0, |y, &coefficient| {
            F::<B>::add(F::<B>::mul(y, x), coefficient)
        })
    }

    fn pseudo_rem<const B: u32>(mut self, divisor: Self) -> Self {
        let pivot = divisor.c[divisor.len - 1];
        while self.len >= divisor.len {
            let shift = self.len - divisor.len;
            let lead = self.c[self.len - 1];
            for coefficient in &mut self.c[..self.len - 1] {
                *coefficient = F::<B>::mul(*coefficient, pivot);
            }
            for (j, &coefficient) in divisor.c[..divisor.len - 1].iter().enumerate() {
                self.c[shift + j] = F::<B>::sub(self.c[shift + j], F::<B>::mul(coefficient, lead));
            }
            self.c[self.len - 1] = 0;
            self = Self::new(self.c);
        }
        self
    }
}

fn membership_gcd<const B: u32>(q: [u64; 4], exponent: u32) -> Poly {
    let mut power = [0, 1, 0, 0];
    for bit in (0..(u32::BITS - 1 - exponent.leading_zeros())).rev() {
        power = square_reduce::<B>(power, q);
        if exponent & (1 << bit) != 0 {
            let lead = power[3];
            power = [
                F::<B>::sub(0, F::<B>::mul(lead, q[0])),
                F::<B>::sub(power[0], F::<B>::mul(lead, q[1])),
                F::<B>::sub(power[1], F::<B>::mul(lead, q[2])),
                F::<B>::sub(power[2], F::<B>::mul(lead, q[3])),
            ];
        }
    }
    power[0] = F::<B>::sub(power[0], 1);
    let (mut a, mut b) = (
        Poly::new([q[0], q[1], q[2], q[3], 1]),
        Poly::new([power[0], power[1], power[2], power[3], 0]),
    );
    while b.len > 1 {
        (a, b) = (b, a.pseudo_rem::<B>(b));
    }
    if b.len == 0 {
        a
    } else {
        b
    }
}
