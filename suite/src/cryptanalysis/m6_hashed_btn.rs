//! Fixed-six implicit-hash micro-screen. No tensor contractor or ECDLP solver.
//! Curve selection is separated from relation trials so FactorDB can certify
//! each candidate order before the selected curve is used.

#[derive(Clone, Copy, Debug)]
pub struct CurveCandidate {
    pub index: usize,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
}

#[derive(Clone, Copy)]
pub struct SplitMix64(pub u64);

impl SplitMix64 {
    pub fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e3779b97f4a7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
        z ^ (z >> 31)
    }
}

/// Enumerate nonsingular curves and exact orders; makes no primality decision.
pub fn curve_candidates(p: u64, seed: u64, count: usize) -> Vec<CurveCandidate> {
    assert!(p > 3 && p % 4 == 3);
    let mut residues = vec![false; p as usize];
    for y in 0..p {
        residues[((y as u128 * y as u128) % p as u128) as usize] = true;
    }
    let mut rng = SplitMix64(seed);
    let mut out = Vec::new();
    let mut index = 0;
    while out.len() < count {
        let a = rng.next() % p;
        let b = rng.next() % p;
        let d = (4 * (a as u128).pow(3) + 27 * (b as u128).pow(2)) % p as u128;
        if d != 0 {
            let mut order = 1;
            for x in 0..p {
                let z = ((x as u128).pow(3) + a as u128 * x as u128 + b as u128)
                    % p as u128;
                order += if z == 0 { 1 } else if residues[z as usize] { 2 } else { 0 };
            }
            out.push(CurveCandidate { index, p, a, b, order });
        }
        index += 1;
        assert!(index < 1024, "too many singular candidates");
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn splitmix_vector_and_curve_count() {
        assert_eq!(SplitMix64(0).next(), 0xe220a8397b1dcdaf);
        let c = curve_candidates(7, 1, 12);
        assert_eq!(c.len(), 12);
        assert!(c.iter().all(|v| v.order >= 1));
    }
}
