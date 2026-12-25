//! Exact, deliberately bounded polynomial screens. This trial-division
//! implementation is for small public fixtures; the production engine uses
//! distinct-degree factorization instead.

use crate::field::Fp;

#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub struct Poly {
    pub coeffs: Vec<u64>, // ascending powers
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct FactorScreen {
    pub degrees: Vec<usize>,
    pub trial_divisions: u64,
}

impl Poly {
    pub fn new(f: Fp, mut coeffs: Vec<u64>) -> Self {
        for c in &mut coeffs {
            *c %= f.order();
        }
        while coeffs.last() == Some(&0) {
            coeffs.pop();
        }
        Self { coeffs }
    }

    pub fn degree(&self) -> Option<usize> {
        self.coeffs.len().checked_sub(1)
    }

    pub fn is_one(&self) -> bool {
        self.coeffs == [1]
    }

    pub fn mul(&self, other: &Self, f: Fp) -> Self {
        if self.coeffs.is_empty() || other.coeffs.is_empty() {
            return Self::new(f, vec![]);
        }
        let mut out = vec![0; self.coeffs.len() + other.coeffs.len() - 1];
        for (i, &a) in self.coeffs.iter().enumerate() {
            for (j, &b) in other.coeffs.iter().enumerate() {
                out[i + j] = f.add(out[i + j], f.mul(a, b));
            }
        }
        Self::new(f, out)
    }

    pub fn derivative(&self, f: Fp) -> Self {
        Self::new(
            f,
            self.coeffs
                .iter()
                .enumerate()
                .skip(1)
                .map(|(i, &c)| f.mul(i as u64, c))
                .collect(),
        )
    }

    pub fn gcd(&self, other: &Self, f: Fp) -> Result<Self, &'static str> {
        let mut a = self.clone();
        let mut b = other.clone();
        while b.degree().is_some() {
            let (_, remainder) = a.div_rem(&b, f)?;
            a = b;
            b = remainder;
        }
        if let Some(d) = a.degree() {
            let inv = f.inv(a.coeffs[d]).ok_or("zero polynomial gcd")?;
            Ok(Self::new(
                f,
                a.coeffs.iter().map(|&c| f.mul(c, inv)).collect(),
            ))
        } else {
            Ok(a)
        }
    }

    pub fn div_rem(&self, divisor: &Self, f: Fp) -> Result<(Self, Self), &'static str> {
        let d = divisor.degree().ok_or("division by zero polynomial")?;
        let inv = f.inv(divisor.coeffs[d]).ok_or("zero leading coefficient")?;
        let mut rem = self.clone();
        let mut quo = vec![0; self.degree().unwrap_or(0).saturating_sub(d) + 1];
        while let Some(rd) = rem.degree() {
            if rd < d {
                break;
            }
            let shift = rd - d;
            let scale = f.mul(rem.coeffs[rd], inv);
            quo[shift] = scale;
            for (j, &c) in divisor.coeffs.iter().enumerate() {
                rem.coeffs[shift + j] = f.sub(rem.coeffs[shift + j], f.mul(scale, c));
            }
            rem = Self::new(f, rem.coeffs);
        }
        Ok((Self::new(f, quo), rem))
    }

    /// Divide out all monic factors up to degree `limit`. The output
    /// contains their degrees, with multiplicity, and the untested remainder.
    /// Each candidate division is counted; there is no timing claim.
    pub fn peel_through(&self, limit: usize, f: Fp) -> Result<(FactorScreen, Self), &'static str> {
        if self.coeffs.is_empty() {
            return Err("zero polynomial has no smoothness decision");
        }
        if self.degree().unwrap_or(0) > 10 || limit > 10 || f.order() > 17 {
            return Err("toy factorization supports degree at most 10 and p at most 17");
        }
        let mut rem = self.clone();
        let mut degrees = Vec::new();
        let mut trial_divisions = 0;
        for d in 1..=limit {
            if rem.degree().unwrap_or(0) < d {
                break;
            }
            let count = f
                .order()
                .checked_pow(d as u32)
                .ok_or("candidate count overflow")?;
            if count > 500_000 {
                return Err("toy factorization candidate budget");
            }
            for code in 0..count {
                if rem.degree().unwrap_or(0) < d {
                    break;
                }
                let mut n = code;
                let mut c = Vec::with_capacity(d + 1);
                for _ in 0..d {
                    c.push(n % f.order());
                    n /= f.order();
                }
                c.push(1);
                let candidate = Self::new(f, c);
                loop {
                    if rem.degree().unwrap_or(0) < d {
                        break;
                    }
                    trial_divisions += 1;
                    let (q, r) = rem.div_rem(&candidate, f)?;
                    if r.degree().is_some() {
                        break;
                    }
                    degrees.push(d);
                    rem = q;
                }
            }
        }
        Ok((
            FactorScreen {
                degrees,
                trial_divisions,
            },
            rem,
        ))
    }

    pub fn factor_degrees(&self, f: Fp) -> Result<FactorScreen, &'static str> {
        let n = self
            .degree()
            .ok_or("zero polynomial has no factorization")?;
        let (mut screen, rem) = self.peel_through(n / 2, f)?;
        if let Some(d) = rem.degree() {
            if d > 0 {
                screen.degrees.push(d);
            }
        }
        screen.degrees.sort_unstable();
        Ok(screen)
    }

    /// Early exact yes/no screen. A false value can be returned after a
    /// degree larger than `bound` survives all smaller trial factors.
    pub fn staged_smooth(&self, bound: usize, f: Fp) -> Result<(bool, u64), &'static str> {
        if bound == 0 {
            return Err("smoothness bound must be positive");
        }
        let (screen, rem) = self.peel_through(bound, f)?;
        Ok((rem.degree().unwrap_or(0) == 0, screen.trial_divisions))
    }
}

#[cfg(test)]
mod tests {
    use super::Poly;
    use crate::field::Fp;

    #[test]
    fn factor_degrees_and_staged_decisions_agree() {
        let f = Fp::new(5).unwrap();
        // Exhaust every monic polynomial of degrees 1..4 over F_5,
        // including repeated factors. This is an exact toy-domain check.
        for d in 1..=4usize {
            for code in 0..5u64.pow(d as u32) {
                let mut n = code;
                let mut c = Vec::new();
                for _ in 0..d {
                    c.push(n % 5);
                    n /= 5;
                }
                c.push(1);
                let poly = Poly::new(f, c);
                let full = poly.factor_degrees(f).unwrap();
                assert_eq!(full.degrees.iter().sum::<usize>(), d);
                for bound in 1..=3 {
                    let (staged, _) = poly.staged_smooth(bound, f).unwrap();
                    assert_eq!(staged, full.degrees.iter().all(|&k| k <= bound));
                }
            }
        }
    }

    #[test]
    fn repeated_factors_and_zero_input() {
        let f = Fp::new(7).unwrap();
        let linear = Poly::new(f, vec![1, 1]);
        let square = linear.mul(&linear, f);
        assert_eq!(square.factor_degrees(f).unwrap().degrees, [1, 1]);
        assert!(Poly::new(f, vec![]).staged_smooth(1, f).is_err());
    }
}
