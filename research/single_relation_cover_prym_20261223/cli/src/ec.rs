use std::fmt;

#[derive(Clone, Copy, Debug, Eq, Hash, PartialEq)]
pub struct Affine {
    pub x: u64,
    pub y: u64,
}

pub type Point = Option<Affine>;

#[derive(Clone, Copy, Default)]
pub struct Work {
    pub field_adds: u64,
    pub field_muls: u64,
    pub field_invs: u64,
    pub field_pow_squares: u64,
    pub ec_adds: u64,
    pub scalar_muls: u64,
    pub point_checks: u64,
    pub prime_divisions: u64,
}

impl std::ops::AddAssign for Work {
    fn add_assign(&mut self, rhs: Self) {
        self.field_adds += rhs.field_adds;
        self.field_muls += rhs.field_muls;
        self.field_invs += rhs.field_invs;
        self.field_pow_squares += rhs.field_pow_squares;
        self.ec_adds += rhs.ec_adds;
        self.scalar_muls += rhs.scalar_muls;
        self.point_checks += rhs.point_checks;
        self.prime_divisions += rhs.prime_divisions;
    }
}

impl fmt::Display for Work {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "field_adds={} field_muls={} field_invs={} field_pow_squares={} ec_adds={} scalar_muls={} point_checks={} prime_divisions={}",
            self.field_adds,
            self.field_muls,
            self.field_invs,
            self.field_pow_squares,
            self.ec_adds,
            self.scalar_muls,
            self.point_checks,
            self.prime_divisions
        )
    }
}

pub fn add(a: u64, b: u64, m: u64, w: &mut Work) -> u64 {
    w.field_adds += 1;
    (a + b) % m
}

pub fn sub(a: u64, b: u64, m: u64, w: &mut Work) -> u64 {
    w.field_adds += 1;
    (a + m - b) % m
}

pub fn mul(a: u64, b: u64, m: u64, w: &mut Work) -> u64 {
    w.field_muls += 1;
    ((a as u128 * b as u128) % m as u128) as u64
}

pub fn pow(mut a: u64, mut e: u64, m: u64, w: &mut Work) -> u64 {
    let mut z = 1;
    while e != 0 {
        if e & 1 != 0 {
            z = mul(z, a, m, w);
        }
        a = mul(a, a, m, w);
        w.field_pow_squares += 1;
        e >>= 1;
    }
    z
}

pub fn inv(a: u64, m: u64, w: &mut Work) -> u64 {
    assert_ne!(a, 0);
    w.field_invs += 1;
    pow(a, m - 2, m, w)
}

pub fn certify_prime(n: u64, w: &mut Work) -> bool {
    if n < 2 {
        return false;
    }
    let mut d = 2;
    while d * d <= n {
        w.prime_divisions += 1;
        if n % d == 0 {
            return false;
        }
        d += 1;
    }
    true
}

pub fn certify_prime_fast(n: u64, w: &mut Work) -> bool {
    if n < 2 {
        return false;
    }
    for small in [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        w.prime_divisions += 1;
        if n == small {
            return true;
        }
        if n % small == 0 {
            return false;
        }
    }
    let mut odd = n - 1;
    let powers_of_two = odd.trailing_zeros();
    odd >>= powers_of_two;
    // This seven-base set is deterministic for every unsigned 64-bit n.
    for base in [2, 325, 9375, 28178, 450775, 9780504, 1795265022] {
        let base = base % n;
        if base == 0 {
            continue;
        }
        let mut value = pow(base, odd, n, w);
        if value == 1 || value == n - 1 {
            continue;
        }
        let mut passed = false;
        for _ in 1..powers_of_two {
            value = mul(value, value, n, w);
            w.field_pow_squares += 1;
            if value == n - 1 {
                passed = true;
                break;
            }
        }
        if !passed {
            return false;
        }
    }
    true
}

#[derive(Clone, Copy)]
pub struct Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub q: u64,
    pub g: Point,
}

pub fn fixture(p: u64) -> Option<(u64, u64, u64)> {
    match p {
        211 => Some((16, 65, 239)),
        1009 => Some((1, 14, 1013)),
        10009 => Some((1, 8, 10099)),
        _ => None,
    }
}

impl Curve {
    pub fn certified_fast_fixture(p: u64, w: &mut Work) -> Self {
        let (a, b, q) = fixture(p).expect("unsupported curve fixture");
        let generator_y = match p {
            211 => 102,
            1009 => 425,
            10009 => 1171,
            _ => unreachable!(),
        };
        assert!(certify_prime_fast(p, w) && certify_prime_fast(q, w));
        let discriminant = add(
            mul(4, mul(a, mul(a, a, p, w), p, w), p, w),
            mul(27, mul(b, b, p, w), p, w),
            p,
            w,
        );
        assert_ne!(discriminant, 0);
        let curve = Self {
            p,
            a,
            b,
            q,
            g: Some(Affine {
                x: 0,
                y: generator_y,
            }),
        };
        assert!(curve.on_curve(curve.g, w));
        assert_eq!(curve.scalar(q, curve.g, w), None);
        // Hasse: #E <= p+1+2 sqrt(p). Since q divides #E and
        // 2q exceeds this upper bound, #E must equal q.
        assert!(2_u128 * q as u128 > p as u128 + 1);
        let gap = 2_u128 * q as u128 - (p as u128 + 1);
        assert!(gap * gap > 4_u128 * p as u128);
        curve
    }

    pub fn certified_fixture(p: u64, w: &mut Work) -> Self {
        let (a, b, q) = fixture(p).expect("unsupported curve fixture");
        assert!(certify_prime(p, w) && certify_prime(q, w));
        let discriminant = add(
            mul(4, mul(a, mul(a, a, p, w), p, w), p, w),
            mul(27, mul(b, b, p, w), p, w),
            p,
            w,
        );
        assert_ne!(discriminant, 0);
        let mut square_roots = vec![0_u8; p as usize];
        let mut first_root = vec![None; p as usize];
        for y in 0..p {
            let square = mul(y, y, p, w) as usize;
            square_roots[square] += 1;
            first_root[square].get_or_insert(y);
        }
        let mut order = 1_u64;
        let mut generator = None;
        for x in 0..p {
            let right = add(
                add(mul(x, mul(x, x, p, w), p, w), mul(a, x, p, w), p, w),
                b,
                p,
                w,
            ) as usize;
            order += square_roots[right] as u64;
            if generator.is_none() {
                generator = first_root[right].map(|y| Affine { x, y });
            }
        }
        assert_eq!(order, q);
        let curve = Self {
            p,
            a,
            b,
            q,
            g: generator,
        };
        assert!(curve.on_curve(curve.g, w));
        assert_eq!(curve.scalar(q, curve.g, w), None);
        curve
    }

    pub fn certified_toy(w: &mut Work) -> Self {
        let (p, a, b, q) = (211, 16, 65, 239);
        assert!(certify_prime(p, w) && certify_prime(q, w));
        let discriminant = add(
            mul(4, mul(a, mul(a, a, p, w), p, w), p, w),
            mul(27, mul(b, b, p, w), p, w),
            p,
            w,
        );
        assert_ne!(discriminant, 0);
        let mut order = 1;
        let mut generator = None;
        for x in 0..p {
            let rhs = add(
                add(mul(x, mul(x, x, p, w), p, w), mul(a, x, p, w), p, w),
                b,
                p,
                w,
            );
            for y in 0..p {
                w.point_checks += 1;
                if mul(y, y, p, w) == rhs {
                    order += 1;
                    if generator.is_none() {
                        generator = Some(Affine { x, y });
                    }
                }
            }
        }
        assert_eq!(order, q);
        let curve = Self {
            p,
            a,
            b,
            q,
            g: generator,
        };
        assert_eq!(curve.scalar(q, curve.g, w), None);
        curve
    }

    pub fn neg(&self, point: Point) -> Point {
        point.map(|p| Affine {
            x: p.x,
            y: (self.p - p.y) % self.p,
        })
    }

    pub fn on_curve(&self, point: Point, w: &mut Work) -> bool {
        w.point_checks += 1;
        let Some(point) = point else {
            return true;
        };
        let left = mul(point.y, point.y, self.p, w);
        let right = add(
            add(
                mul(point.x, mul(point.x, point.x, self.p, w), self.p, w),
                mul(self.a, point.x, self.p, w),
                self.p,
                w,
            ),
            self.b,
            self.p,
            w,
        );
        left == right
    }

    pub fn plus(&self, left: Point, right: Point, w: &mut Work) -> Point {
        w.ec_adds += 1;
        let (Some(p), Some(r)) = (left, right) else {
            return left.or(right);
        };
        if p.x == r.x && (p.y + r.y) % self.p == 0 {
            return None;
        }
        let slope = if p == r {
            let numerator = add(
                mul(3, mul(p.x, p.x, self.p, w), self.p, w),
                self.a,
                self.p,
                w,
            );
            let denominator = mul(2, p.y, self.p, w);
            mul(numerator, inv(denominator, self.p, w), self.p, w)
        } else {
            let numerator = sub(r.y, p.y, self.p, w);
            let denominator = sub(r.x, p.x, self.p, w);
            mul(numerator, inv(denominator, self.p, w), self.p, w)
        };
        let x = sub(
            sub(mul(slope, slope, self.p, w), p.x, self.p, w),
            r.x,
            self.p,
            w,
        );
        let y = sub(
            mul(slope, sub(p.x, x, self.p, w), self.p, w),
            p.y,
            self.p,
            w,
        );
        Some(Affine { x, y })
    }

    pub fn scalar(&self, mut k: u64, point: Point, w: &mut Work) -> Point {
        w.scalar_muls += 1;
        let mut result = None;
        let mut base = point;
        while k != 0 {
            if k & 1 != 0 {
                result = self.plus(result, base, w);
            }
            base = self.plus(base, base, w);
            k >>= 1;
        }
        result
    }
}

#[cfg(test)]
mod fixture_certification_tests {
    use super::*;

    #[test]
    fn hasse_certificate_matches_full_fixture_counts() {
        for p in [211, 1009, 10009] {
            let mut fast_work = Work::default();
            let fast = Curve::certified_fast_fixture(p, &mut fast_work);
            let mut census_work = Work::default();
            let census = Curve::certified_fixture(p, &mut census_work);
            assert_eq!(
                (fast.p, fast.a, fast.b, fast.q, fast.g),
                (census.p, census.a, census.b, census.q, census.g)
            );
        }
    }
}
