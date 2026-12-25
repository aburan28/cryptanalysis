//! Per-curve support coverage of the small-`x` factor base on toy genus-2
//! Jacobians (Lead 6 of `docs/notes/growing-m-ksum-leads-20261206/`).
//!
//! For each squarefree `C : y^2 = x^5 + 3x^3 + 2x^2 + x + c` over `F_p`, build
//! the factor base of the first `B = floor(sqrt(p))` places in increasing `x`,
//! sample random reduced degree-2 divisors `D = P_1 + P_2`, and count how many
//! are supported on the factor base (`decompose_over_factor_base`).  This is
//! the *support* coverage of the `x`-box, not the full Jacobian `m`-sum target
//! oracle; it is the first per-curve measurement for Lead 6.
//!
//! ```sh
//! cargo run --release --example growing_m_genus2_coverage
//! ```
//!
//! Output is exploratory, `[pcc:unverified]`; no claim is recorded here.

use num_bigint::BigUint;
use num_traits::{One, Zero};

use cryptanalysis_suite::cryptanalysis::hyperelliptic_index_calculus::{
    build_factor_base, decompose_over_factor_base,
};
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

fn main() {
    let p = 101u64;
    let samples = 4000usize;
    let mut rng = XorShift(0x9E37_79B9_7F4A_7C15);
    println!(
        "p={p} genus=2 B=floor(sqrt(p))={} samples={samples}",
        (p as f64).sqrt() as usize
    );
    println!(
        "{:>3} {:>7} {:>5} {:>6} {:>6} {:>12} {:>12} {:>10}",
        "c", "|C|", "cut", "|F|", "#Jac", "support-rate", "heuristic", "max-x"
    );
    let b = (p as f64).sqrt() as usize;
    for c in 1..=8u64 {
        let curve = curve_over(p, c);
        if !is_squarefree(&curve) {
            continue;
        }
        let pts = affine_points(&curve, p);
        if pts.is_empty() {
            continue;
        }
        let fb = build_factor_base(&curve, b);
        if fb.len() < 2 {
            continue;
        }
        let max_x = fb
            .entries
            .iter()
            .map(|e| e.x.clone())
            .max()
            .unwrap_or_else(BigUint::zero);
        let jac = brute_force_jac_order_via_lpoly(&curve);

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
            let sum = d1.add(&d2, &curve);
            tried += 1;
            if sum.is_identity() {
                continue;
            }
            if decompose_over_factor_base(&curve, &sum, &fb).is_some() {
                ok += 1;
            }
        }
        let rate = if tried == 0 {
            0.0
        } else {
            ok as f64 / tried as f64
        };
        let heur = (fb.len() as f64 / pts.len() as f64).powi(2);
        println!(
            "{:>3} {:>7} {:>5} {:>6} {:>6} {:>12.5} {:>12.5} {:>10}",
            c,
            pts.len(),
            b,
            fb.len(),
            jac,
            rate,
            heur,
            max_x
        );
    }
    println!("\n[pcc:unverified] support coverage only; not the Jacobian m-sum oracle.");
}
