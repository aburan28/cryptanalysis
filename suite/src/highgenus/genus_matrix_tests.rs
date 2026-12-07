//! Explicit genus 2-11 test matrix for hyperelliptic curves.
//!
//! This test suite verifies that the highgenus module supports every genus
//! from 2 through 11 for hyperelliptic curves, with full group law operations.
//! Each genus is tested independently to ensure the Cantor algorithm and
//! related operations work correctly across the full range.

#[cfg(test)]
mod tests {
    use crate::highgenus::cantor::HyperellipticCurve;
    use crate::highgenus::fp::Fp;
    use crate::highgenus::poly::Poly;
    use crate::highgenus::JacobianGroup;
    use rand::rngs::StdRng;
    use rand::SeedableRng;

    /// Test that we can create a hyperelliptic curve at each genus 2-11.
    #[test]
    fn curve_creation_genus_2_to_11() {
        let mut rng = StdRng::seed_from_u64(42);
        let field = Fp::new(1000003u64).expect("prime field creation failed");

        for genus in 2..=11u32 {
            let curve = HyperellipticCurve::random(field, genus, &mut rng)
                .unwrap_or_else(|e| panic!("Failed to create genus {genus} curve: {e}"));
            
            assert_eq!(curve.genus, genus, "Genus mismatch for genus {genus}");
            assert_eq!(curve.f.degree().unwrap(), (2 * genus + 1) as usize, "Degree mismatch for genus {genus}");
        }
    }

    /// Test divisor operations at each genus 2-11.
    #[test]
    fn divisor_operations_genus_2_to_11() {
        let mut rng = StdRng::seed_from_u64(123);
        let field = Fp::new(1000033u64).expect("prime field creation failed");

        for genus in 2..=11u32 {
            let curve = HyperellipticCurve::random(field, genus, &mut rng)
                .unwrap_or_else(|e| panic!("Failed to create genus {genus} curve: {e}"));

            // Create random divisors
            let d1 = curve.random_element(1, &mut rng);
            let d2 = curve.random_element(1, &mut rng);

            // Test addition
            let sum = curve.add(&d1, &d2);
            curve.validate(&sum).unwrap_or_else(|e| panic!("Sum invalid at genus {genus}: {e}"));

            // Test negation
            let neg_d1 = curve.neg(&d1);
            curve.validate(&neg_d1).unwrap_or_else(|e| panic!("Negation invalid at genus {genus}: {e}"));

            // Test that d1 + (-d1) = 0
            let zero_sum = curve.add(&d1, &neg_d1);
            assert!(zero_sum.is_identity(), "d1 + (-d1) != 0 at genus {genus}");
        }
    }

    /// Test scalar multiplication at each genus 2-11.
    #[test]
    fn scalar_multiplication_genus_2_to_11() {
        let mut rng = StdRng::seed_from_u64(456);
        let field = Fp::new(1000037u64).expect("prime field creation failed");

        for genus in 2..=11u32 {
            let curve = HyperellipticCurve::random(field, genus, &mut rng)
                .unwrap_or_else(|e| panic!("Failed to create genus {genus} curve: {e}"));

            let d = curve.random_element(1, &mut rng);
            
            // Test [2]D = D + D
            let d2 = curve.scalar_mul(&num_bigint::BigUint::from(2u32), &d);
            let d_manual = curve.add(&d, &d);
            assert_eq!(d2, d_manual, "Scalar mul [2] mismatch at genus {genus}");

            // Test [3]D = [2]D + D
            let d3 = curve.scalar_mul(&num_bigint::BigUint::from(3u32), &d);
            let d3_manual = curve.add(&d2, &d);
            assert_eq!(d3, d3_manual, "Scalar mul [3] mismatch at genus {genus}");

            // Test [0]D = 0
            let d0 = curve.scalar_mul(&num_bigint::BigUint::from(0u32), &d);
            assert!(d0.is_identity(), "Scalar mul [0] not identity at genus {genus}");
        }
    }

    /// Test JacobianGroup trait implementation at each genus 2-11.
    #[test]
    fn jacobian_group_trait_genus_2_to_11() {
        let mut rng = StdRng::seed_from_u64(789);
        let field = Fp::new(1000039u64).expect("prime field creation failed");

        for genus in 2..=11u32 {
            let curve = HyperellipticCurve::random(field, genus, &mut rng)
                .unwrap_or_else(|e| panic!("Failed to create genus {genus} curve: {e}"));

            let d1 = curve.random_element(1, &mut rng);
            let d2 = curve.random_element(1, &mut rng);

            // Test trait methods
            let identity = curve.identity();
            assert!(identity.is_identity(), "Identity not identity at genus {genus}");

            let sum = curve.add(&d1, &d2);
            let neg_sum = curve.neg(&sum);
            let double_sum = curve.double(&sum);
            
            curve.validate(&sum).unwrap_or_else(|e| panic!("Sum invalid via trait at genus {genus}: {e}"));
            curve.validate(&neg_sum).unwrap_or_else(|e| panic!("Neg invalid via trait at genus {genus}: {e}"));
            curve.validate(&double_sum).unwrap_or_else(|e| panic!("Double invalid via trait at genus {genus}: {e}"));

            // Test hash64 and negation_class_key
            let _hash = curve.hash64(&sum);
            let _neg_key = curve.negation_class_key(&sum);

            // Test group_ops counter
            curve.set_group_ops(0);
            let _ = curve.add(&d1, &d2);
            assert!(curve.group_ops() > 0, "group_ops not incremented at genus {genus}");
        }
    }

    /// Test random element generation at each genus 2-11.
    #[test]
    fn random_element_genus_2_to_11() {
        let mut rng = StdRng::seed_from_u64(101112);
        let field = Fp::new(1000081u64).expect("prime field creation failed");

        for genus in 2..=11u32 {
            let curve = HyperellipticCurve::random(field, genus, &mut rng)
                .unwrap_or_else(|e| panic!("Failed to create genus {genus} curve: {e}"));

            // Test random elements of different degrees
            for max_degree in 1..=3 {
                let elem = curve.random_element(max_degree, &mut rng);
                curve.validate(&elem).unwrap_or_else(|e| panic!("Random element invalid at genus {genus}, degree {max_degree}: {e}"));
            }
        }
    }
}
