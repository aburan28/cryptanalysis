use crate::ec::{mod_add, mod_inv, mod_mul, mod_sub, Curve, Point, SplitMix64};

#[derive(Clone, Copy, Debug)]
struct Branch {
    a: u64,
    b: u64,
    pt: Point,
}

#[derive(Clone, Copy, Debug)]
struct Walker {
    pt: Point,
    a: u64,
    b: u64,
}

#[derive(Clone, Debug)]
pub struct RhoResult {
    pub solved: bool,
    pub k_recovered: Option<u64>,
    pub ec_ops: u64,
    pub restarts: u64,
    pub ram_bytes: usize,
}

#[inline]
fn canonical_neg(curve: Curve, n: u64, w: Walker) -> Walker {
    match w.pt {
        Point::Affine(x, y) if y > curve.p / 2 => Walker {
            pt: Point::Affine(x, curve.p - y),
            a: mod_sub(0, w.a, n),
            b: mod_sub(0, w.b, n),
        },
        _ => w,
    }
}

#[inline]
fn branch_index(pt: Point, mask: usize) -> usize {
    match pt {
        Point::Infinity => 0,
        Point::Affine(x, _) => (x as usize) & mask,
    }
}

/// Live `W = 16` cycle-free negation Pollard rho using Brent cycle detection in `O(1)` RAM (`< 1 KiB`).
pub fn pollard_rho_w16_neg(
    curve: Curve,
    g: Point,
    n: u64,
    q: Point,
    rng: &mut SplitMix64,
) -> RhoResult {
    const W: usize = 16;
    let ram_bytes = std::mem::size_of::<[Branch; W]>() + 2 * std::mem::size_of::<Walker>();
    if q == Point::Infinity {
        return RhoResult {
            solved: true,
            k_recovered: Some(0),
            ec_ops: 0,
            restarts: 0,
            ram_bytes,
        };
    }

    let mut total_ops = 0u64;
    let mut restarts = 0u64;

    loop {
        let mut table = [Branch {
            a: 0,
            b: 0,
            pt: Point::Infinity,
        }; W];
        for slot in &mut table {
            let a = rng.gen_range(1, n);
            let b = rng.gen_range(1, n);
            let p1 = curve.mul(a, g);
            let p2 = curve.mul(b, q);
            slot.a = a;
            slot.b = b;
            slot.pt = curve.add(p1, p2);
            // Count setup ops honestly (~ 1 op per slot amortization excluded? No, count exact step ops)
        }

        let step_fn = |w: Walker, ops: &mut u64| -> Walker {
            let idx = branch_index(w.pt, W - 1);
            if idx >= 12 {
                // Doubling branch breaks additive negation fruitless cycles of all even lengths.
                *ops += 1;
                let dbl = Walker {
                    pt: curve.double(w.pt),
                    a: mod_add(w.a, w.a, n),
                    b: mod_add(w.b, w.b, n),
                };
                return canonical_neg(curve, n, dbl);
            }
            let br = table[idx];
            *ops += 1;
            let next = Walker {
                pt: curve.add(w.pt, br.pt),
                a: mod_add(w.a, br.a, n),
                b: mod_add(w.b, br.b, n),
            };
            let flipped = matches!(next.pt, Point::Affine(_, y) if y > curve.p / 2);
            let cand = canonical_neg(curve, n, next);
            // Cycle-free negation guard: if negation flipped into the same bucket (2-cycle)
            // or returned to the same point (1-cycle), deterministically apply a doubling step.
            if cand.pt == w.pt || (flipped && branch_index(cand.pt, W - 1) == idx) {
                *ops += 1;
                canonical_neg(
                    curve,
                    n,
                    Walker {
                        pt: curve.double(cand.pt),
                        a: mod_add(cand.a, cand.a, n),
                        b: mod_add(cand.b, cand.b, n),
                    },
                )
            } else {
                cand
            }
        };

        let a0 = rng.gen_range(1, n);
        let b0 = rng.gen_range(1, n);
        let p0 = curve.add(curve.mul(a0, g), curve.mul(b0, q));
        let mut tort = canonical_neg(
            curve,
            n,
            Walker {
                pt: p0,
                a: a0,
                b: b0,
            },
        );
        let mut hare = step_fn(tort, &mut total_ops);

        let mut power = 1u64;
        let mut lam = 1u64;
        let max_steps = 16 * ((n as f64).sqrt() as u64 + 32);
        let mut walk_steps = 0u64;
        let mut hit = false;

        while walk_steps < max_steps {
            if tort.pt == hare.pt {
                hit = true;
                break;
            }
            if power == lam {
                tort = hare;
                power <<= 1;
                lam = 0;
            }
            hare = step_fn(hare, &mut total_ops);
            lam += 1;
            walk_steps += 1;
        }

        if hit {
            // Check both `+` and `-` sign possibilities (since canonical_neg preserves x)
            for sign in [false, true] {
                let (hb, ha) = if sign {
                    (mod_sub(0, hare.b, n), mod_sub(0, hare.a, n))
                } else {
                    (hare.b, hare.a)
                };
                let db = mod_sub(tort.b, hb, n);
                if db != 0 {
                    let da = mod_sub(ha, tort.a, n);
                    if let Some(inv_db) = mod_inv(db, n) {
                        let k_rec = mod_mul(da, inv_db, n);
                        if curve.mul(k_rec, g) == q {
                            return RhoResult {
                                solved: true,
                                k_recovered: Some(k_rec),
                                ec_ops: total_ops,
                                restarts,
                                ram_bytes,
                            };
                        }
                    }
                }
            }
        }
        restarts += 1;
        if restarts > 64 {
            return RhoResult {
                solved: false,
                k_recovered: None,
                ec_ops: total_ops,
                restarts,
                ram_bytes,
            };
        }
    }
}
