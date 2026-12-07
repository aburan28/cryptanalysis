//! Per-curve Jacobian `m`-sum coverage of the small-`x` factor base on toy
//! genus-2 Jacobians (Lead 6 of `docs/notes/growing-m-ksum-leads-20261206/`).
//!
//! For each squarefree `C : y^2 = x^5 + 3x^3 + 2x^2 + x + c` over `F_p`, build
//! the factor base of the first `B_m = round(#Jac^(1/m))` places in increasing
//! `x`, enumerate every `m`-tuple sum (with repetition), and look up random
//! reduced degree-2 targets.  This is the Jacobian `m`-sum coverage, not just
//! the support coverage of the companion `growing_m_genus2_coverage` instrument.
//!
//! ```sh
//! cargo run --release --example growing_m_genus2_msum
//! ```
//!
//! Output is exploratory, `[pcc:unverified]`; no claim is recorded here.

use std::collections::HashMap;

use num_bigint::BigUint;
use num_traits::{One, Zero};

use cryptanalysis_suite::cryptanalysis::hyperelliptic_index_calculus::build_factor_base;
use cryptanalysis_suite::prime_hyperelliptic::{
    brute_force_jac_order_via_lpoly, FpPoly, HyperellipticCurveP, MumfordDivisorP,
};

fn curve_over(p: u64, c: u64) -> HyperellipticCurveP {
    let p = BigUint::from(p);
    let coeffs = vec![
        BigUint::from(c) % &p,
        BigUint::from(1u32),
        BigUint::from(2u32),
        BigUint::from(3u32),
        BigUint::zero(),
        BigUint::one(),
    ];
    let f = FpPoly::from_coeffs(coeffs, p.clone());
    HyperellipticCurveP::new(p, f, 2)
}

fn is_squarefree(curve: &HyperellipticCurveP) -> bool {
    let p = &curve.p;
    let d: Vec<BigUint> = curve
        .f
        .coeffs
        .iter()
        .enumerate()
        .skip(1)
        .map(|(i, c)| (c * BigUint::from(i as u64)) % p)
        .collect();
    let deriv = FpPoly::from_coeffs(d, p.clone());
    if deriv.is_zero() {
        return false;
    }
    curve.f.gcd(&deriv).degree() == Some(0)
}

fn affine_points(curve: &HyperellipticCurveP, p: u64) -> Vec<(BigUint, BigUint)> {
    let mut pts = Vec::new();
    for x in 0..p {
        let xb = BigUint::from(x);
        let rhs = curve.f.eval(&xb);
        for y in 0..p {
            let yb = BigUint::from(y);
            if (&yb * &yb) % &curve.p == rhs {
                pts.push((xb.clone(), yb));
            }
        }
    }
    pts
}

fn key(d: &MumfordDivisorP) -> Vec<u32> {
    let mut k = Vec::new();
    k.push(d.u.coeffs.len() as u32);
    for c in &d.u.coeffs {
        k.extend(c.to_u32_digits());
        k.push(u32::MAX);
    }
    k.push(d.v.coeffs.len() as u32);
    for c in &d.v.coeffs {
        k.extend(c.to_u32_digits());
        k.push(u32::MAX);
    }
    k
}

struct XorShift(u64);
impl XorShift {
    fn next(&mut self) -> u64 {
        let mut x = self.0;
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        self.0 = x;
        x
    }
}

fn root_estimate(jac: &BigUint, m: u32) -> usize {
    // #Jac^(1/m) as f64 is enough for a toy curve; clamp to a sane range.
    let n = jac.to_string().parse::<f64>().unwrap_or(1.0);
    let b = n.powf(1.0 / m as f64).round() as usize;
    b.clamp(2, 4096)
}

fn main() {
    let p = 101u64;
    let samples = 2000usize;
    let mut rng = XorShift(0xD1B5_4A32_D192_ED03);
    println!("p={p} genus=2 samples={samples} (per curve, per m)");
    println!(
        "{:>3} {:>6} {:>7} {:>4} {:>6} {:>6} {:>10} {:>10}",
        "c", "#Jac", "B_m", "m", "|F|", "tuples", "distinct", "coverage"
    );
    let mut hits = 0usize;
    let mut sampled = 0usize;
    let _ = (&mut hits, &mut sampled);
    for c in 1..=8u64 {
        let curve = curve_over(p, c);
        if !is_squarefree(&curve) {
            continue;
        }
        let pts = affine_points(&curve, p);
        if pts.is_empty() {
            continue;
        }
        let jac = brute_force_jac_order_via_lpoly(&curve);
        for m in [2u32, 3u32] {
            let bm = root_estimate(&jac, m);
            let fb = build_factor_base(&curve, bm);
            let n = fb.len();
            if n < 2 {
                continue;
            }
            let mut sums: HashMap<Vec<u32>, u64> = HashMap::new();
            let mut tuples = 0u64;
            if m == 2 {
                for i in 0..n {
                    for j in i..n {
                        let s = fb.entries[i]
                            .divisor
                            .add(&fb.entries[j].divisor, &curve);
                        *sums.entry(key(&s)).or_default() += 1;
                        tuples += 1;
                    }
                }
            } else {
                for i in 0..n {
                    for j in i..n {
                        let s1 = fb.entries[i]
                            .divisor
                            .add(&fb.entries[j].divisor, &curve);
                        for k in j..n {
                            let s = s1.add(&fb.entries[k].divisor, &curve);
                            *sums.entry(key(&s)).or_default() += 1;
                            tuples += 1;
                        }
                    }
                }
            }
            let distinct = sums.len();
            let mut ok = 0usize;
            let mut tried = 0usize;
            while tried < samples {
                let i = (rng.next() as usize) % pts.len();
                let j = (rng.next() as usize) % pts.len();
                if i == j {
                    continue;
                }
                let d1 = match MumfordDivisorP::from_point(&curve, &pts[i].0, &pts[i].1) {
                    Some(d) => d,
                    None => continue,
                };
                let d2 = match MumfordDivisorP::from_point(&curve, &pts[j].0, &pts[j].1) {
                    Some(d) => d,
                    None => continue,
                };
                let target = d1.add(&d2, &curve);
                tried += 1;
                if target.is_identity() {
                    continue;
                }
                if sums.contains_key(&key(&target)) {
                    ok += 1;
                }
            }
            let coverage = if tried == 0 {
                0.0
            } else {
                ok as f64 / tried as f64
            };
            println!(
                "{:>3} {:>6} {:>7} {:>4} {:>6} {:>6} {:>10} {:>10.5}",
                c,
                jac,
                bm,
                m,
                n,
                tuples,
                distinct,
                coverage
            );
        }
    }
    println!("\n[pcc:unverified] Jacobian m-sum coverage on toy curves; no claim.");
}
