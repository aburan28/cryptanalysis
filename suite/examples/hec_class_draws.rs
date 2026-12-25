//! The random classes behind the `c_J` calibration on a small field
//! (`ic hec` item 31): on `y^m = F(x)` over `F_p`, classes drawn from places
//! of degree <= 2 (the draw before the fix) and from places of degree
//! `class_place_degree` (after it): their degrees, the time per addition on
//! the calibration chain `x_{i+2} = x_{i+1} + x_i`, and the time per
//! addition of a relation-walk step (a class plus a sum of two places of
//! degree <= 5). Single runs, not benchmark records. [pcc:unverified]
//!
//! Usage: `cargo run --release --example hec_class_draws -- p m c0 c1 ... cn`
//! (the coefficients of `F`, constant first; `F` monic and squarefree).
//! The matrix's genus-30 cell: `3 4 2 2 0 2 2 2 2 2 2 1 1 0 0 1 1 0 2 1 1 0 2 1`.
use cryptanalysis_suite::highgenus::kummer::{Ideal, SuperellipticCurve};
use cryptanalysis_suite::highgenus::pipeline::class_place_degree;
use cryptanalysis_suite::highgenus::{fp::Fp, poly::Poly};
use rand::{rngs::StdRng, RngCore, SeedableRng};
use std::time::Instant;

fn chain(c: &SuperellipticCurve, x0: Ideal, x1: Ideal) -> Vec<Ideal> {
    let mut xs = vec![x0, x1];
    while xs.len() <= 64 {
        let n = xs.len();
        let s = c.add_classes(&xs[n - 1], &xs[n - 2]);
        xs.push(s);
    }
    xs
}

fn per_add_us(c: &SuperellipticCurve, xs: &[Ideal]) -> f64 {
    let t = Instant::now();
    for w in xs.windows(2) {
        std::hint::black_box(c.add_classes(&w[0], &w[1]));
    }
    t.elapsed().as_secs_f64() / (xs.len() - 1) as f64 * 1e6
}

fn main() {
    let a: Vec<u64> = std::env::args()
        .skip(1)
        .map(|s| s.parse().expect("integers"))
        .collect();
    assert!(a.len() >= 4, "usage: p m c0 c1 ... cn");
    let (p, m) = (a[0], a[1] as u32);
    let k = Fp::new(p).expect("prime p");
    let f = Poly::from_coeffs(a[2..].to_vec(), &k);
    let c = SuperellipticCurve::from_squarefree(k, m, f).expect("a curve");
    let g = c.genus;
    let d_new = class_place_degree(k.q_f64(), g, 2);
    println!(
        "y^{m} = F(x), deg F = {}, over F_{p}: genus {g}",
        a.len() - 3
    );
    let mut rng = StdRng::seed_from_u64(7);
    let mut generic = None;
    for d in [2, d_new] {
        let xs = chain(
            &c,
            c.random_element(d, &mut rng),
            c.random_element(d, &mut rng),
        );
        let degs: Vec<usize> = xs.iter().map(Ideal::degree).collect();
        println!(
            "places of degree <= {d}: drawn classes of degree {} and {}; chain degrees {:?}",
            degs[0],
            degs[1],
            &degs[..12]
        );
        println!("  {:.1} us per addition on the chain", per_add_us(&c, &xs));
        generic = Some(xs[64].clone());
    }
    let mut places = Vec::new();
    while places.len() < 40 {
        let d = 1 + (rng.next_u64() as usize) % 5;
        let pi = Poly::random_irreducible(d, &k, &mut rng);
        places.extend(c.places_above(&pi, &mut rng).into_iter().map(|(pl, _)| pl));
    }
    let steps: Vec<Ideal> = (0..16)
        .map(|i| {
            c.add_classes(
                &places[i % places.len()],
                &places[(7 * i + 3) % places.len()],
            )
        })
        .collect();
    let mut x = generic.expect("drawn");
    let t = Instant::now();
    let mut degree = 0;
    for i in 0..64 {
        x = c.add_classes(&x, &steps[i % 16]);
        degree += x.degree();
    }
    println!(
        "walk steps: {:.1} us per addition, mean degree {:.1}",
        t.elapsed().as_secs_f64() / 64.0 * 1e6,
        degree as f64 / 64.0
    );
}
