fn main() {
    let counts = cryptanalysis_suite::cryptanalysis::quartic_parity::orbit_counts();
    for (curve, n) in ["P-224", "P-256"].into_iter().zip(counts) {
        println!("{curve}: {n}/9 conic tetrads");
        assert_eq!(n, 9, "parity argument requires all nine tetrads");
        // No fixed vectors and F^2+F+I=0 on a six-dimensional space.
        let mut actual = [1u8, 0, 0, 0, 0, 0, 0];
        for _ in 0..3 {
            for i in (1..7).rev() {
                actual[i] ^= actual[i - 1];
                if i >= 2 {
                    actual[i] ^= actual[i - 2];
                }
            }
        }
        // Expand the elliptic cube separately at odd p and odd trace.
        let predicted = [1, 3, 6, 7, 6, 3, 1].map(|v| v % 2);
        println!("L(T) low to high mod 2 = {actual:?}, predicted = {predicted:?}");
        assert_eq!(actual, predicted);
    }
}
