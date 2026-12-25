//! Small exact modular relation matrix for the fixed challenge campaign.

use std::collections::BTreeMap;

use num_bigint::BigUint;
use num_traits::{One, Zero};

/// Reduced rows of `[orbit coefficients, -target coefficient | a]`.
#[derive(Clone)]
pub(crate) struct RelationMatrix {
    width: usize,
    prime: BigUint,
    rows: BTreeMap<usize, Vec<BigUint>>,
}

impl RelationMatrix {
    pub(crate) fn new(base_columns: usize, prime: BigUint) -> Result<Self, String> {
        if base_columns == 0 || prime <= BigUint::from(2u8) {
            return Err("invalid relation matrix dimensions or modulus".into());
        }
        Ok(Self {
            width: base_columns + 1,
            prime,
            rows: BTreeMap::new(),
        })
    }

    pub(crate) fn push(
        &mut self,
        coefficients: &[BigUint],
        a: &BigUint,
        b: &BigUint,
    ) -> Result<bool, String> {
        if coefficients.len() + 1 != self.width {
            return Err("relation row has the wrong number of columns".into());
        }
        let mut row: Vec<_> = coefficients.iter().map(|x| x % &self.prime).collect();
        let b = b % &self.prime;
        row.push(if b.is_zero() {
            BigUint::zero()
        } else {
            &self.prime - b
        });
        row.push(a % &self.prime);
        for (&pivot, old) in &self.rows {
            let factor = row[pivot].clone();
            if !factor.is_zero() {
                subtract(&mut row, old, &factor, &self.prime);
            }
        }
        let pivot = (0..self.width).find(|&i| !row[i].is_zero());
        let Some(pivot) = pivot else {
            return if row[self.width].is_zero() {
                Ok(false)
            } else {
                Err("inconsistent relation matrix".into())
            };
        };
        let inverse = row[pivot].modpow(&(&self.prime - BigUint::from(2u8)), &self.prime);
        if (&row[pivot] * &inverse) % &self.prime != BigUint::one() {
            return Err("relation pivot is not invertible".into());
        }
        for value in &mut row {
            *value = (&*value * &inverse) % &self.prime;
        }
        for old in self.rows.values_mut() {
            let factor = old[pivot].clone();
            if !factor.is_zero() {
                subtract(old, &row, &factor, &self.prime);
            }
        }
        self.rows.insert(pivot, row);
        Ok(true)
    }

    pub(crate) fn rank(&self) -> usize {
        self.rows.len()
    }

    /// A last-column pivot uniquely pins the target even when other columns
    /// are free. The caller must check the returned scalar against the target.
    pub(crate) fn target(&self) -> Option<BigUint> {
        self.rows
            .get(&(self.width - 1))
            .map(|row| row[self.width].clone())
    }
}

fn subtract(row: &mut [BigUint], other: &[BigUint], factor: &BigUint, prime: &BigUint) {
    for (x, y) in row.iter_mut().zip(other) {
        *x = (&*x + prime - ((factor * y) % prime)) % prime;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn n(x: u8) -> BigUint {
        BigUint::from(x)
    }

    #[test]
    fn reduces_and_detects_dependent_or_inconsistent_relations() {
        let mut matrix = RelationMatrix::new(2, n(17)).unwrap();
        assert!(matrix.push(&[n(1), n(0)], &n(3), &n(0)).unwrap());
        assert!(matrix.push(&[n(0), n(1)], &n(7), &n(0)).unwrap());
        assert_eq!(matrix.target(), None);
        assert!(matrix.push(&[n(1), n(1)], &n(5), &n(1)).unwrap());
        assert_eq!(matrix.rank(), 3);
        assert_eq!(matrix.target(), Some(n(5)));
        assert!(!matrix.push(&[n(2), n(2)], &n(10), &n(2)).unwrap());
        assert!(matrix.push(&[n(2), n(2)], &n(11), &n(2)).is_err());
    }

    #[test]
    fn target_can_be_pinned_with_free_base_columns() {
        let mut matrix = RelationMatrix::new(2, n(17)).unwrap();
        matrix.push(&[n(0), n(0)], &n(12), &n(1)).unwrap();
        assert_eq!(matrix.rank(), 1);
        assert_eq!(matrix.target(), Some(n(5)));
    }
}
