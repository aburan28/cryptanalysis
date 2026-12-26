//! Small, exhaustive checks for the genus-three elliptic cube criterion.
//! The first two counts give a decision conditional on their provenance.
//! Only the enumerator below supplies evidence for the actual curves.

type Poly = [i128; 7];

struct Field {
    p: usize,
    degree: usize,
    size: usize,
    modulus: [usize; 3],
}

fn digits(mut n: usize, p: usize) -> [usize; 3] {
    std::array::from_fn(|_| {
        let digit = n % p;
        n /= p;
        digit
    })
}

impl Field {
    fn new(p: usize, degree: usize) -> Self {
        assert!(matches!(p, 3 | 5 | 7) && (1..=3).contains(&degree));
        let size = p.pow(degree as u32);
        // In degrees two and three, absence of a root proves irreducibility.
        let modulus = if degree == 1 {
            [0; 3]
        } else {
            (0..size)
                .map(|n| digits(n, p))
                .find(|c| {
                    (0..p).all(|x| c[..degree].iter().rev().fold(1, |v, b| (v * x + b) % p) != 0)
                })
                .expect("irreducible polynomial")
        };
        Self {
            p,
            degree,
            size,
            modulus,
        }
    }

    fn square(&self, x: usize) -> usize {
        let v = digits(x, self.p);
        let mut t = [0usize; 5];
        for i in 0..self.degree {
            for j in 0..self.degree {
                t[i + j] += v[i] * v[j];
            }
        }
        for i in (self.degree..2 * self.degree - 1).rev() {
            let lead = t[i] % self.p;
            for j in 0..self.degree {
                t[i - self.degree + j] += (self.p - lead) * self.modulus[j];
            }
        }
        t[..self.degree]
            .iter()
            .rev()
            .fold(0, |r, c| r * self.p + c % self.p)
    }

    // Charts Z=1 and (Y,Z)=(1,0). The last projective point [1:0:0]
    // never lies on this diagonal quartic.
    fn count(&self, a: usize) -> i128 {
        assert!(
            (1..self.p).contains(&a),
            "singular or noncanonical coefficient"
        );
        let powers: Vec<_> = (0..self.size)
            .map(|x| digits(self.square(self.square(x)), self.p))
            .collect();
        let mut n = 0;
        for x in &powers {
            for y in &powers {
                if (0..self.degree)
                    .all(|i| (x[i] + y[i] + if i == 0 { a } else { 0 }) % self.p == 0)
                {
                    n += 1;
                }
            }
            if (x[0] + 1) % self.p == 0 && x[1..] == [0, 0] {
                n += 1;
            }
        }
        n
    }
}

#[derive(Debug, PartialEq)]
enum Decision {
    Inconsistent,
    Match,
    Mismatch,
}

// Restricted to the frozen small fields. Passing the bounds is necessary
// but does not establish that an arbitrary count pair comes from a curve.
fn decide(p: i128, n1: i128, n2: i128, t: i128) -> Decision {
    use Decision::*;
    if !matches!(p, 3 | 5 | 7)
        || !(0..=6).contains(&t.abs_diff(0))
        || t * t > 4 * p
        || !(0..=p * p + p + 1).contains(&n1)
        || !(n1..=p.pow(4) + p * p + 1).contains(&n2)
        || (n2 - n1) % 2 != 0
    {
        return Inconsistent;
    }
    let s = p + 1 - n1;
    let u = p * p + 1 - n2 + 6 * p;
    if u > 12 * p || 3 * u < s * s {
        return Inconsistent;
    }
    if u - 2 * t * s + 3 * t * t == 0 {
        Match
    } else {
        Mismatch
    }
}

fn reconstruct(p: i128, counts: [i128; 3]) -> Poly {
    let [s1, s2, s3] = std::array::from_fn(|i| p.pow(i as u32 + 1) + 1 - counts[i]);
    let a = -s1;
    let b2 = -s2 - a * s1;
    assert_eq!(b2 % 2, 0);
    let b = b2 / 2;
    let c3 = -s3 - a * s2 - b * s1;
    assert_eq!(c3 % 3, 0);
    [1, a, b, c3 / 3, p * b, p * p * a, p.pow(3)]
}

fn cube(p: i128, t: i128) -> Poly {
    let mut out = [0; 7];
    out[0] = 1;
    for _ in 0..3 {
        for i in (1..7).rev() {
            out[i] -= t * out[i - 1];
            if i >= 2 {
                out[i] += p * out[i - 2];
            }
        }
    }
    out
}

/// Return a complete, deterministic TSV report for the frozen panel.
///
/// # Panics
/// If any count or coefficient comparison contradicts the protocol.
pub fn report() -> String {
    use std::fmt::Write;
    let mut out = String::from("p\ta\tN1\tN2\tN3\tmatching_trace\tcoefficients_low_to_high\n");
    let mut matches = 0;
    let mut rows = 0;
    for prime in [3usize, 5, 7] {
        let fields = [1, 2, 3].map(|d| Field::new(prime, d));
        let p = prime as i128;
        for a in 1..prime {
            let counts = fields.each_ref().map(|f| f.count(a));
            let [n1, n2, n3] = counts;
            let l = reconstruct(p, counts);
            let mut found = None;
            for t in -p..=p {
                if t * t > 4 * p {
                    continue;
                }
                let verdict = decide(p, n1, n2, t);
                assert_ne!(verdict, Decision::Inconsistent);
                assert_eq!(
                    verdict == Decision::Match,
                    l == cube(p, t),
                    "p={p}, a={a}, t={t}"
                );
                if verdict == Decision::Match {
                    assert!(found.replace(t).is_none());
                    matches += 1;
                }
            }
            rows += 1;
            let trace = found.map_or_else(|| "none".into(), |v| v.to_string());
            writeln!(out, "{p}\t{a}\t{n1}\t{n2}\t{n3}\t{trace}\t{l:?}").unwrap();
        }
    }
    assert!(matches > 0 && matches < rows);
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    // Second implementation. Represent each element by its coefficients
    // modulo a different irreducible polynomial and multiply by Horner's rule.
    fn character_count(p: i64, d: usize, a: i64) -> i128 {
        let q = p.pow(d as u32);
        let decode = |v: i64| (0..d).map(|i| v / p.pow(i as u32) % p).collect::<Vec<_>>();
        let modulus = if d == 1 {
            vec![0]
        } else {
            (0..q)
                .rev()
                .map(decode)
                .find(|c| {
                    (0..p).all(|x| {
                        (x.pow(d as u32)
                            + c.iter()
                                .enumerate()
                                .map(|(i, b)| b * x.pow(i as u32))
                                .sum::<i64>())
                            % p
                            != 0
                    })
                })
                .unwrap()
        };
        let roots = |x: &[i64]| -> i128 {
            if x.iter().all(|&b| b == 0) {
                return 1;
            }
            let g = if (q - 1) % 4 == 0 { 4 } else { 2 };
            let mut pow = decode(1);
            for _ in 0..(q - 1) / g {
                let mut acc = vec![0; d];
                for &b in x.iter().rev() {
                    let carry = acc[d - 1];
                    acc.rotate_right(1);
                    acc[0] = 0;
                    for j in 0..d {
                        acc[j] = (acc[j] + b * pow[j] - carry * modulus[j]).rem_euclid(p);
                    }
                }
                pow = acc;
            }
            if pow == decode(1) {
                g.into()
            } else {
                0
            }
        };
        // Sum the fiber sizes over u = X^4 instead of listing (X,Y).
        let mut n = roots(&decode(p - 1));
        for i in 0..q {
            let u = decode(i);
            let mut v: Vec<_> = u.iter().map(|b| (-b).rem_euclid(p)).collect();
            v[0] = (v[0] - a).rem_euclid(p);
            n += roots(&u) * roots(&v);
        }
        n
    }

    #[test]
    fn independent_fibers() {
        for p in [3, 5, 7] {
            for d in 1..=3 {
                let f = Field::new(p, d);
                for a in 1..p {
                    assert_eq!(
                        f.count(a),
                        character_count(p as i64, d, a as i64),
                        "p={p} d={d} a={a}"
                    );
                }
            }
        }
    }

    #[test]
    fn equal_first_count_distinct_second_count() {
        let good = [1, 2, 3].map(|d| Field::new(5, d).count(1));
        let bad = [1, 2, 3].map(|d| Field::new(5, d).count(2));
        assert_eq!(good, [0, 44, 192]);
        assert_eq!(bad, [0, 20, 96]);
        assert_eq!(decide(5, good[0], good[1], 2), Decision::Match);
        assert_eq!(decide(5, bad[0], bad[1], 2), Decision::Mismatch);
        assert_eq!(reconstruct(5, good), cube(5, 2));
        assert_ne!(reconstruct(5, bad), cube(5, 2));
    }
    #[test]
    fn invalid_pairs() {
        for (n1, n2, t) in [
            (-1, 10, 0),
            (4, 3, 0),
            (4, 9, 0),
            (4, 30, 0),
            (4, 10, 4),
            (4, 10, i128::MIN),
        ] {
            assert_eq!(decide(3, n1, n2, t), Decision::Inconsistent);
        }
    }
    #[test]
    #[should_panic(expected = "singular")]
    fn singular() {
        Field::new(3, 1).count(0);
    }
    #[test]
    fn third_count_and_trace_mutations() {
        let counts = [1, 2, 3].map(|d| Field::new(3, d).count(1));
        let [x, y, z] = counts;
        assert_eq!(decide(3, x, y, 0), Decision::Match);
        assert_eq!(decide(3, x, y, 1), Decision::Mismatch);
        assert_eq!(reconstruct(3, counts), cube(3, 0));
        assert_ne!(reconstruct(3, [x, y, z + 3]), cube(3, 0));
    }
    #[test]
    fn panel() {
        assert_eq!(report().lines().count(), 13);
    }
}
