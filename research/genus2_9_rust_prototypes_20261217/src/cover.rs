//! One-point cubic-cover degree schedules on explicit bounded equations.

use crate::{field::Fp, polynomial::Poly};

#[derive(Clone, Debug)]
pub struct CubicCover {
    pub field: Fp,
    pub rhs: Poly,
    pub degree: usize,
}

impl CubicCover {
    pub fn squarefree_sample(field: Fp, degree: usize) -> Result<Self, &'static str> {
        if field.order() == 3 || ![7, 8, 10].contains(&degree) {
            return Err("unsupported cubic-cover sample");
        }
        // Search fixed low coefficients so the displayed equation has
        // squarefree RHS over the algebraic closure, certified by gcd.
        for constant in 1..field.order() {
            let mut coeffs = vec![0; degree + 1];
            coeffs[0] = constant;
            coeffs[1] = 1;
            coeffs[degree] = 1;
            let rhs = Poly::new(field, coeffs);
            if rhs.gcd(&rhs.derivative(field), field)?.degree() == Some(0) {
                return Ok(Self { field, rhs, degree });
            }
        }
        Err("no squarefree cubic-cover sample")
    }

    /// Example f1 f2^2, with four and two distinct linear factors.
    pub fn genus_five_split_sample(field: Fp) -> Result<Self, &'static str> {
        if field.order() < 7 || field.order() == 3 {
            return Err("unsupported split cubic-cover sample");
        }
        let mut f1 = Poly::new(field, vec![1]);
        let mut f2 = Poly::new(field, vec![1]);
        for a in 0..4 {
            f1 = f1.mul(&Poly::new(field, vec![field.sub(0, a), 1]), field);
        }
        for a in 4..6 {
            f2 = f2.mul(&Poly::new(field, vec![field.sub(0, a), 1]), field);
        }
        if f1.gcd(&f2, field)?.degree() != Some(0)
            || f1.gcd(&f1.derivative(field), field)?.degree() != Some(0)
            || f2.gcd(&f2.derivative(field), field)?.degree() != Some(0)
        {
            return Err("split sample branch factors are not distinct");
        }
        let rhs = f1.mul(&f2.mul(&f2, field), field);
        Ok(Self {
            field,
            rhs,
            degree: 8,
        })
    }

    pub fn line_substitution(&self, ell: usize) -> Poly {
        let field = self.field;
        let mut y = vec![0; ell + 1];
        y[0] = 1;
        y[ell] = 1;
        let line = Poly::new(field, y);
        let cube = line.mul(&line, field).mul(&line, field);
        let mut coeffs = vec![0; cube.coeffs.len().max(self.rhs.coeffs.len())];
        for (i, &c) in cube.coeffs.iter().enumerate() {
            coeffs[i] = field.add(coeffs[i], c);
        }
        for (i, &c) in self.rhs.coeffs.iter().enumerate() {
            coeffs[i] = field.sub(coeffs[i], c);
        }
        Poly::new(field, coeffs)
    }

    /// Formal residual degree for a line of degree ell through a chosen
    /// base divisor. The base divisor and Picard identity are not computed.
    pub fn residual_degree(&self, ell: usize) -> Result<usize, &'static str> {
        if ell == 0 || ell > 4 {
            return Err("line degree outside toy schedule");
        }
        Ok((3 * ell).max(self.degree) - ell - 1)
    }

    pub fn one_point_genus(&self) -> Result<usize, &'static str> {
        if self.degree % 3 == 0
            || self
                .rhs
                .gcd(&self.rhs.derivative(self.field), self.field)?
                .degree()
                != Some(0)
        {
            return Err("one-point genus formula requires squarefree RHS and gcd(3,n)=1");
        }
        Ok(self.degree - 1)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn cubic_cover_schedules_are_from_actual_substitutions() {
        let field = Fp::new(11).unwrap();
        for (n, genus, ell, residual) in [(7, 6, 2, 4), (8, 7, 2, 5), (10, 9, 3, 6)] {
            let cover = CubicCover::squarefree_sample(field, n).unwrap();
            assert_eq!(cover.one_point_genus(), Ok(genus));
            assert_eq!(
                cover.line_substitution(ell).degree(),
                Some((3 * ell).max(n))
            );
            assert_eq!(cover.residual_degree(ell), Ok(residual));
        }
        let split = CubicCover::genus_five_split_sample(field).unwrap();
        assert_eq!(split.rhs.degree(), Some(8));
        assert_eq!(split.residual_degree(2), Ok(5));
    }
}
