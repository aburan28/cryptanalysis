//! Coefficient growth of class-group composition over `m` steps (Lead 1
//! boundary of `docs/notes/growing-m-ksum-leads-20261206/`).
//!
//! On the imaginary quadratic order of discriminant `D = -10007`, start from
//! the non-principal form `(2, 1, (p+1)/8)` and repeatedly square it.  Two
//! encodings:
//!
//! * **lazy**: Cohen's composition without the final Lagrange reduction;
//! * **reduced**: the same composition followed by `reduce()`.
//!
//! The lazy coefficients grow by about one field element per step; the reduced
//! ones stay `O(L)`.  That is the two regimes recorded for the class-group
//! boundary: lazy costs `U = Omega(m^2 L)`, per-step reduction costs
//! `U = Omega(m L^2)`.
//!
//! ```sh
//! cargo run --release --example growing_m_classgroup_growth
//! ```
//!
//! Output is exploratory, `[pcc:unverified]`; no claim is recorded here.

use num_bigint::BigInt;
use num_integer::Integer;
use num_traits::{One, Zero};

use cryptanalysis_suite::isogeny::class_group::BinaryQuadraticForm;

/// Cohen 5.4.7 composition, without the final `reduce()`.
fn compose_unreduced(f: &BinaryQuadraticForm, g: &BinaryQuadraticForm) -> BinaryQuadraticForm {
    let disc = f.discriminant();
    let (a1, b1, _c1, a2, b2, c2) = if f.a <= g.a {
        (f.a.clone(), f.b.clone(), f.c.clone(), g.a.clone(), g.b.clone(), g.c.clone())
    } else {
        (g.a.clone(), g.b.clone(), g.c.clone(), f.a.clone(), f.b.clone(), f.c.clone())
    };
    let two = BigInt::from(2);
    let s = (&b1 + &b2) / &two;
    let n = (&b2 - &b1) / &two;
    let eg1 = a2.extended_gcd(&a1);
    let (d1, y1) = (eg1.gcd, eg1.y);
    let (d, x2, y2) = if s.mod_floor(&d1).is_zero() {
        (d1.clone(), BigInt::zero(), -y1.clone())
    } else {
        let eg2 = s.extended_gcd(&d1);
        (eg2.gcd, eg2.x, -(&eg2.y * &y1))
    };
    let v1 = &a1 / &d;
    let v2 = &a2 / &d;
    let r = (&y2 * &n * &v2 - &x2 * &c2).mod_floor(&v1);
    let b3 = &b2 + &two * &v2 * &r;
    let a3 = &v1 * &v2;
    let c3 = (&b3 * &b3 - &disc) / (&a3 * BigInt::from(4));
    BinaryQuadraticForm { a: a3, b: b3, c: c3 }
}

fn bits(x: &BigInt) -> u64 {
    x.bits()
}

fn main() {
    let p = 10007u64;
    let disc = -BigInt::from(p);
    // (2, 1, (p+1)/8) has discriminant 1 - 8c = -p.
    let start = BinaryQuadraticForm::new(
        BigInt::from(2),
        BigInt::one(),
        BigInt::from((p + 1) / 8),
        &disc,
    )
    .expect("non-principal form of discriminant -p");
    println!("p={p} D={disc} start=(2,1,{})", (p + 1) / 8);
    use std::io::Write;
    let mut out = std::io::stdout();
    println!("{:>3} {:>6} {:>6} {:>6} {:>10} {:>10}", "m", "lazy a", "lazy b", "lazy c", "red a", "red b");

    let mut lazy = start.clone();
    let mut red = start.clone();
    for m in 1..=8u32 {
        lazy = compose_unreduced(&lazy, &lazy);
        red = red.compose(&red);
        writeln!(
            out,
            "{:>3} {:>6} {:>6} {:>6} {:>10} {:>10}",
            m,
            bits(&lazy.a),
            bits(&lazy.b),
            bits(&lazy.c),
            bits(&red.a),
            bits(&red.b)
        )
        .unwrap();
        out.flush().unwrap();
    }
    println!("\n[pcc:unverified] coefficient-growth instrument; no claim.");
}
