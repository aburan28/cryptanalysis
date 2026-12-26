//! Panel 3: Explicit Vélu `ell`-isogenies over `GF(q^7)` (`q in {3, 5}`), isogeny-class
//! reachability & `v_2` parity obstruction audit (`IDEA-20261024-7be1c6`), and live
//! odd-degree Vélu isogeny walks measuring hitting length to the `g = 7` locus `J_7`.

use crate::census::{ConstructN7Row, Curve};
use crate::field::{Rng, SmallField};
use std::collections::{BTreeMap, HashSet};

/// Affine point on `y^2 = x^3 + a2*x^2 + a4*x + a6` over `SmallField` (`None` = infinity).
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Point {
    Inf,
    Aff(u32, u32),
}

pub fn pt_neg(f: &SmallField, p: Point) -> Point {
    match p {
        Point::Inf => Point::Inf,
        Point::Aff(x, y) => Point::Aff(x, f.neg(y)),
    }
}

pub fn pt_add(f: &SmallField, c: &Curve, p: Point, q: Point) -> Point {
    match (p, q) {
        (Point::Inf, r) | (r, Point::Inf) => r,
        (Point::Aff(x1, y1), Point::Aff(x2, y2)) => {
            if x1 == x2 {
                if y1 != y2 || y1 == 0 {
                    return Point::Inf;
                }
                // Doubling: lam = (3 x1^2 + 2 a2 x1 + a4) / (2 y1)
                let num = c.dcubic(f, x1);
                let den = f.mul(f.int(2), y1);
                let lam = f.div(num, den);
                let x3 = f.sub(f.sub(f.sub(f.mul(lam, lam), c.a2), x1), x1);
                let y3 = f.sub(f.mul(lam, f.sub(x1, x3)), y1);
                Point::Aff(x3, y3)
            } else {
                let lam = f.div(f.sub(y2, y1), f.sub(x2, x1));
                let x3 = f.sub(f.sub(f.sub(f.mul(lam, lam), c.a2), x1), x2);
                let y3 = f.sub(f.mul(lam, f.sub(x1, x3)), y1);
                Point::Aff(x3, y3)
            }
        }
    }
}

pub fn pt_mul(f: &SmallField, c: &Curve, mut p: Point, mut k: u64) -> Point {
    let mut acc = Point::Inf;
    while k > 0 {
        if k & 1 == 1 {
            acc = pt_add(f, c, acc, p);
        }
        p = pt_add(f, c, p, p);
        k >>= 1;
    }
    acc
}

/// Sample a random point on `c` over `SmallField`.
pub fn random_point(f: &SmallField, c: &Curve, rng: &mut Rng) -> Point {
    loop {
        let x = rng.below(f.size);
        let rhs = c.cubic(f, x);
        if let Some(y) = f.sqrt(rhs) {
            let y_final = if rng.next_u64() & 1 == 1 { f.neg(y) } else { y };
            return Point::Aff(x, y_final);
        }
    }
}

/// Exact Vélu odd-degree `ell`-isogeny codomain curve from a generator `Q` of order `ell`
/// on `y^2 = x^3 + a2*x^2 + a4*x + a6` (valid in every odd characteristic `p >= 3`).
pub fn velu_odd_isogeny_codomain(
    f: &SmallField,
    c: &Curve,
    gen: Point,
    ell: u64,
) -> Curve {
    debug_assert!(ell >= 3 && ell % 2 == 1);
    let half = (ell - 1) / 2;
    let mut cur = gen;
    let mut v_sum = 0u32;
    let mut w_sum = 0u32;
    for _ in 0..half {
        let Point::Aff(xq, yq) = cur else {
            panic!("kernel generator order strictly less than ell");
        };
        let gx = c.dcubic(f, xq);
        let vq = f.mul(f.int(2), gx);
        let uq = f.mul(f.int(4), f.mul(yq, yq));
        let wq = f.add(uq, f.mul(xq, vq));
        v_sum = f.add(v_sum, vq);
        w_sum = f.add(w_sum, wq);
        cur = pt_add(f, c, cur, gen);
    }
    let a4p = f.sub(c.a4, f.mul(f.int(5), v_sum));
    let a6p = f.sub(
        f.sub(c.a6, f.mul(f.int(4), f.mul(c.a2, v_sum))),
        f.mul(f.int(7), w_sum),
    );
    Curve {
        a2: c.a2,
        a4: a4p,
        a6: a6p,
    }
}

/// Quadratic twist of `y^2 = x^3 + a2*x^2 + a4*x + a6` by a nonsquare `d` in `SmallField`:
/// `y^2 = x^3 + d*a2*x^2 + d^2*a4*x + d^3*a6`.
pub fn quadratic_twist(f: &SmallField, c: &Curve, d: u32) -> Curve {
    let d2 = f.mul(d, d);
    let d3 = f.mul(d2, d);
    Curve {
        a2: f.mul(d, c.a2),
        a4: f.mul(d2, c.a4),
        a6: f.mul(d3, c.a6),
    }
}

/// Ascend a `4 | #E(K)` curve via `K`-rational 2-isogenies to the split crater (`E(K)[2] = (Z/2)^2`).
pub fn ascend_to_split(f: &SmallField, mut c: Curve) -> (Curve, u64) {
    let short = f.characteristic() > 3;
    let mut steps = 0u64;
    while c.roots(f).len() < 3 && steps < 16 {
        let nbs = c.two_isogeny_neighbors(f, short);
        if nbs.is_empty() {
            break;
        }
        // Pick neighbor with larger 2-torsion (or first neighbor to climb volcano)
        let best = nbs
            .into_iter()
            .max_by_key(|nb| nb.roots(f).len())
            .unwrap();
        c = best;
        steps += 1;
    }
    (c, steps)
}

/// Factor small odd primes `3 <= ell <= 97` dividing `n`.
fn small_odd_prime_factors(mut n: u64) -> Vec<u64> {
    let mut out = Vec::new();
    while n.is_multiple_of(2) {
        n /= 2;
    }
    let mut p = 3u64;
    while p <= 97 && p * p <= n {
        if n.is_multiple_of(p) {
            out.push(p);
            while n.is_multiple_of(p) {
                n /= p;
            }
        }
        p += 2;
    }
    if n > 1 && n <= 97 {
        out.push(n);
    }
    out
}

/// Find a random nontrivial `ell`-torsion point on `c` with known order `ord` (`ell | ord`).
fn find_ell_torsion(
    f: &SmallField,
    c: &Curve,
    ord: u64,
    ell: u64,
    rng: &mut Rng,
) -> Option<Point> {
    let cof = ord / ell;
    for _ in 0..48 {
        let p = random_point(f, c, rng);
        let q = pt_mul(f, c, p, cof);
        if q != Point::Inf && pt_mul(f, c, q, ell) == Point::Inf {
            return Some(q);
        }
    }
    None
}

/// Take one odd-degree `K`-rational Vélu `ell`-isogeny step from `c` (preserving trace `t`
/// and staying on the split locus `E(K)[2] = (Z/2)^2`). Uses both `E(K)[ell]` and the
/// quadratic twist `E^d(K)[ell]` (whose `x`-coordinates define a `K`-rational `ell`-isogeny on `E`).
#[allow(clippy::too_many_arguments)]
pub fn random_odd_velu_step(
    f: &SmallField,
    c: &Curve,
    ord: u64,
    ord_tw: u64,
    nonsq: u32,
    primes_e: &[u64],
    primes_tw: &[u64],
    rng: &mut Rng,
) -> Option<(Curve, u64)> {
    let total_choices = primes_e.len() + primes_tw.len();
    if total_choices == 0 {
        return None;
    }
    for _ in 0..16 {
        let pick = rng.below_usize(total_choices);
        if pick < primes_e.len() {
            let ell = primes_e[pick];
            if let Some(q) = find_ell_torsion(f, c, ord, ell, rng) {
                let c2 = velu_odd_isogeny_codomain(f, c, q, ell);
                if c2.disc(f) != 0 {
                    return Some((c2, ell));
                }
            }
        } else {
            let ell = primes_tw[pick - primes_e.len()];
            let c_tw = quadratic_twist(f, c, nonsq);
            if let Some(q) = find_ell_torsion(f, &c_tw, ord_tw, ell, rng) {
                let c2_tw = velu_odd_isogeny_codomain(f, &c_tw, q, ell);
                let inv_d = f.inv(nonsq);
                let c2 = quadratic_twist(f, &c2_tw, inv_d);
                if c2.disc(f) != 0 {
                    return Some((c2, ell));
                }
            }
        }
    }
    None
}

/// Summary of `n = 7` isogeny-class reachability & `v_2` parity obstruction (`q in {3, 5, 7}`).
#[derive(Clone, Debug)]
pub struct N7VolcanoRow {
    pub q: u32,
    pub q_mod_4: u32,
    pub classes_4div_total: u64,
    pub classes_4div_v2_eq_2: u64,
    pub classes_4div_v2_ge_3: u64,
    pub classes_reached_total: u64,
    pub classes_reached_v2_eq_2: u64,
    pub classes_reached_v2_ge_3: u64,
    pub reached_share_all_4div: f64,
    pub reached_share_v2_ge_3: f64,
    pub v2_eq_2_curve_hits: u64,
    pub v2_ge_3_curve_hits: u64,
}

pub fn analyze_n7_volcano(row: &ConstructN7Row) -> N7VolcanoRow {
    let qq = u64::from(row.q).pow(7);
    let p_char = i64::from(row.q);
    let bound = (2.0 * (qq as f64).sqrt()).floor() as i64;
    let mut tot_4div = 0u64;
    let mut tot_v2_2 = 0u64;
    let mut tot_v2_3p = 0u64;
    for t_val in -bound..=bound {
        if t_val % p_char == 0 {
            continue;
        }
        let ord = (qq as i64 + 1 - t_val) as u64;
        if ord.is_multiple_of(4) {
            tot_4div += 1;
            if ord.trailing_zeros() == 2 {
                tot_v2_2 += 1;
            } else {
                tot_v2_3p += 1;
            }
        }
    }

    let mut reached_all: HashSet<u64> = HashSet::new();
    let mut reached_v2_2: HashSet<u64> = HashSet::new();
    let mut reached_v2_3p: HashSet<u64> = HashSet::new();
    let mut curve_v2_2 = 0u64;
    let mut curve_v2_3p = 0u64;

    for &(_j, ord, tw) in &row.hit_orders {
        for &o in &[ord, tw] {
            let tr = qq as i64 + 1 - o as i64;
            if tr % p_char == 0 {
                continue;
            }
            reached_all.insert(o);
            if o.trailing_zeros() == 2 {
                reached_v2_2.insert(o);
                curve_v2_2 += 1;
            } else {
                reached_v2_3p.insert(o);
                curve_v2_3p += 1;
            }
        }
    }

    N7VolcanoRow {
        q: row.q,
        q_mod_4: row.q % 4,
        classes_4div_total: tot_4div,
        classes_4div_v2_eq_2: tot_v2_2,
        classes_4div_v2_ge_3: tot_v2_3p,
        classes_reached_total: reached_all.len() as u64,
        classes_reached_v2_eq_2: reached_v2_2.len() as u64,
        classes_reached_v2_ge_3: reached_v2_3p.len() as u64,
        reached_share_all_4div: reached_all.len() as f64 / tot_4div.max(1) as f64,
        reached_share_v2_ge_3: reached_v2_3p.len() as f64 / tot_v2_3p.max(1) as f64,
        v2_eq_2_curve_hits: curve_v2_2,
        v2_ge_3_curve_hits: curve_v2_3p,
    }
}

/// Live charged Vélu isogeny-walk benchmark result on `GF(q^7)`.
#[derive(Clone, Debug)]
pub struct LiveWalkRow {
    pub q: u32,
    pub trials: u64,
    pub hits: u64,
    pub censored: u64,
    pub mean_steps_uncensored: f64,
    pub median_steps_uncensored: f64,
    pub inverse_split_density: f64,
    pub ratio_mean_to_inv_density: f64,
    pub total_velu_steps: u64,
    pub verified_order_preserving_steps: u64,
    pub ell_histogram: BTreeMap<u64, u64>,
}

/// Run `trials` live charged Vélu odd-degree isogeny walks on `GF(q^7)` (`q in {3, 5}`)
/// starting from random ordinary split curves (in unobstructed `v_2` classes where a genus-7
/// neighbor exists, plus exact order-preservation checks).
pub fn run_live_velu_walks(
    q: u32,
    j7_set: &HashSet<u32>,
    split_density: f64,
    trials: u64,
    max_steps: u64,
    seed: u64,
) -> LiveWalkRow {
    let f = SmallField::build(q, 7);
    let qq = u64::from(f.size);
    let nonsq = (1..f.size).find(|&x| !f.is_sq(x)).unwrap();
    let mut rng = Rng::new(seed ^ (u64::from(q) << 32));

    let mut hit_steps: Vec<u64> = Vec::with_capacity(trials as usize);
    let mut censored = 0u64;
    let mut total_steps = 0u64;
    let mut verified_steps = 0u64;
    let mut ell_hist: BTreeMap<u64, u64> = BTreeMap::new();

    let mut done = 0u64;
    while done < trials {
        // Draw random split curve y^2 = x(x - 1)(x - lam) = x^3 - (1+lam)x^2 + lam*x
        let lam = 2 + rng.below(f.size - 2);
        let c0 = Curve {
            a2: f.neg(f.add(1, lam)),
            a4: lam,
            a6: 0,
        };
        if c0.disc(&f) == 0 {
            continue;
        }
        let j0 = c0.j_invariant(&f);
        if f.in_fq(j0) {
            continue;
        }
        let ord = c0.order(&f);
        let tr = qq as i64 + 1 - ord as i64;
        if tr % i64::from(q) == 0 {
            continue; // ordinary only
        }
        // For q = 3 mod 4, restrict live walk to v_2 >= 3 classes (where J_7 is non-empty);
        // the v_2 = 2 obstruction is measured and reported separately!
        if q % 4 == 3 && ord.trailing_zeros() == 2 {
            continue;
        }
        let ord_tw = 2 * qq + 2 - ord;
        let primes_e = small_odd_prime_factors(ord);
        let primes_tw = small_odd_prime_factors(ord_tw);
        if primes_e.is_empty() && primes_tw.is_empty() {
            continue;
        }

        // Start walk (step 0 = already in J_7?)
        let mut cur = c0;
        let mut step = 0u64;
        let mut hit = j7_set.contains(&j0);
        while !hit && step < max_steps {
            if let Some((nxt, ell)) = random_odd_velu_step(
                &f, &cur, ord, ord_tw, nonsq, &primes_e, &primes_tw, &mut rng,
            ) {
                step += 1;
                total_steps += 1;
                *ell_hist.entry(ell).or_insert(0) += 1;
                // Spot-check exact order preservation on first 50 steps total
                if verified_steps < 50 {
                    assert_eq!(nxt.order(&f), ord, "Velu isogeny must preserve #E(K)");
                    verified_steps += 1;
                }
                cur = nxt;
                let jcur = cur.j_invariant(&f);
                if j7_set.contains(&jcur) {
                    hit = true;
                }
            } else {
                break;
            }
        }
        if hit {
            hit_steps.push(step);
        } else {
            censored += 1;
        }
        done += 1;
    }

    hit_steps.sort_unstable();
    let hits = hit_steps.len() as u64;
    let mean_steps = if hits > 0 {
        hit_steps.iter().sum::<u64>() as f64 / hits as f64
    } else {
        max_steps as f64
    };
    let median_steps = if hits > 0 {
        hit_steps[(hits / 2) as usize] as f64
    } else {
        max_steps as f64
    };
    let inv_dens = 1.0 / split_density;

    LiveWalkRow {
        q,
        trials,
        hits,
        censored,
        mean_steps_uncensored: mean_steps,
        median_steps_uncensored: median_steps,
        inverse_split_density: inv_dens,
        ratio_mean_to_inv_density: mean_steps / inv_dens,
        total_velu_steps: total_steps,
        verified_order_preserving_steps: verified_steps,
        ell_histogram: ell_hist,
    }
}
