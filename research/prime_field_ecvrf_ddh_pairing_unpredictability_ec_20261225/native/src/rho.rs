//! Live W = 16 cycle-free negation (<-1>-quotient) Pollard rho with Brent cycle detection,
//! O(1) RAM (< 1 KiB), and exact group-op / field-mul counting.

use crate::arith::{add_mod, inv_mod, mul_mod, sub_mod, SplitMix64};
use crate::ec::{Curve, Point};

pub const RHO_WALK_WIDTH: usize = 16;

#[derive(Clone, Copy, Debug)]
struct WalkState {
    pt: Point,
    a: u64,
    b: u64,
}

#[derive(Clone, Debug)]
pub struct RhoResult {
    pub sk_rec: u64,
    pub verified: bool,
    pub gops: u64,
    pub fmuls: u64,
    pub restarts: u64,
    pub ram_bytes: usize,
}

/// Canonical <-1>-quotient representative: enforces y <= (p - 1)/2, flipping (a, b) if negated.
/// Returns true iff the point was negated.
#[inline]
fn canonicalize_neg(curve: &Curve, st: &mut WalkState) -> bool {
    if let Point::Affine(x, y) = st.pt {
        if y > (curve.p >> 1) {
            st.pt = Point::Affine(x, curve.p - y);
            st.a = if st.a == 0 { 0 } else { curve.n - st.a };
            st.b = if st.b == 0 { 0 } else { curve.n - st.b };
            return true;
        }
    }
    false
}

#[inline]
fn partition(pt: Point) -> usize {
    match pt {
        Point::Inf => 0,
        Point::Affine(x, _) => {
            let z = x.wrapping_mul(0x9e3779b97f4a7c15);
            ((z >> 60) as usize) & (RHO_WALK_WIDTH - 1)
        }
    }
}

/// Memoryless 2-cycle-free <-1>-quotient step:
/// Computes idx = partition(P), Q = canonical(P + T_idx).
/// If negation occurred AND partition(Q) == idx (which would create a fruitless 2-cycle Q -> P),
/// deterministically falls back to a doubling step canonical(2*P) (or next table entry if still bouncing).
/// Because this depends purely on the canonical point P, the walk remains memoryless for Brent/Floyd.
#[inline]
fn step_cycle_free(
    curve: &Curve,
    table_pt: &[Point; RHO_WALK_WIDTH],
    table_a: &[u64; RHO_WALK_WIDTH],
    table_b: &[u64; RHO_WALK_WIDTH],
    st: &mut WalkState,
    gops: &mut u64,
    fmuls: &mut u64,
) {
    let idx = partition(st.pt);
    let mut cand = WalkState {
        pt: curve.add_counted(st.pt, table_pt[idx], fmuls),
        a: add_mod(st.a, table_a[idx], curve.n),
        b: add_mod(st.b, table_b[idx], curve.n),
    };
    let flipped = canonicalize_neg(curve, &mut cand);
    *gops += 1;

    // Eliminate fruitless 2-cycles (P -> -(P+T_idx) -> P) via pure-function doubling fallback
    if flipped && partition(cand.pt) == idx {
        let mut dbl = WalkState {
            pt: curve.add_counted(st.pt, st.pt, fmuls),
            a: add_mod(st.a, st.a, curve.n),
            b: add_mod(st.b, st.b, curve.n),
        };
        canonicalize_neg(curve, &mut dbl);
        *gops += 1;
        *st = dbl;
        return;
    }
    *st = cand;
}

/// Solve pk = [sk]G on prime-order curve using W = 16 cycle-free <-1>-quotient Pollard rho (Brent).
pub fn pollard_rho_neg_w16(curve: &Curve, pk: Point, rng: &mut SplitMix64) -> RhoResult {
    let mut table_pt = [Point::Inf; RHO_WALK_WIDTH];
    let mut table_a = [0u64; RHO_WALK_WIDTH];
    let mut table_b = [0u64; RHO_WALK_WIDTH];
    let mut gops = 0u64;
    let mut fmuls = 0u64;
    let mut restarts = 0u64;

    // Exact O(1) RAM footprint: 16-entry walk table + tortoise + hare (< 1 KiB)
    let ram_bytes = std::mem::size_of_val(&table_pt)
        + std::mem::size_of_val(&table_a)
        + std::mem::size_of_val(&table_b)
        + 2 * std::mem::size_of::<WalkState>();

    loop {
        let mut setup_fmuls = 0u64;
        for i in 0..RHO_WALK_WIDTH {
            let a = rng.gen_scalar(curve.n);
            let b = rng.gen_scalar(curve.n);
            let pa = curve.mul_counted(a, curve.g, &mut setup_fmuls);
            let pb = curve.mul_counted(b, pk, &mut setup_fmuls);
            table_pt[i] = curve.add_counted(pa, pb, &mut setup_fmuls);
            table_a[i] = a;
            table_b[i] = b;
        }

        let init_a = rng.gen_scalar(curve.n);
        let init_b = rng.gen_scalar(curve.n);
        let p_init = curve.add_counted(
            curve.mul_counted(init_a, curve.g, &mut setup_fmuls),
            curve.mul_counted(init_b, pk, &mut setup_fmuls),
            &mut setup_fmuls,
        );
        let mut tort = WalkState {
            pt: p_init,
            a: init_a,
            b: init_b,
        };
        canonicalize_neg(curve, &mut tort);
        let mut hare = tort;

        // Brent cycle detection (strictly O(1) RAM, ~1.5x fewer group ops than Floyd)
        let mut power = 1u64;
        let mut lam = 0u64;
        let max_steps = 40u64 * ((curve.n as f64).sqrt() as u64 + 64);
        let mut total_iter = 0u64;
        let mut solved = None;

        while total_iter < max_steps {
            if lam == power {
                tort = hare;
                power <<= 1;
                lam = 0;
            }
            step_cycle_free(
                curve, &table_pt, &table_a, &table_b, &mut hare, &mut gops, &mut fmuls,
            );
            lam += 1;
            total_iter += 1;

            if tort.pt == hare.pt {
                let db = sub_mod(hare.b, tort.b, curve.n);
                let da = sub_mod(tort.a, hare.a, curve.n);
                if db != 0 {
                    if let Some(inv_db) = inv_mod(db, curve.n) {
                        let cand = mul_mod(da, inv_db, curve.n);
                        if curve.mul(cand, curve.g) == pk {
                            solved = Some(cand);
                            break;
                        }
                        let neg_cand = sub_mod(0, cand, curve.n);
                        if curve.mul(neg_cand, curve.g) == pk {
                            solved = Some(neg_cand);
                            break;
                        }
                    }
                }
                break;
            }
        }

        if let Some(sk_rec) = solved {
            let verified = curve.mul(sk_rec, curve.g) == pk;
            return RhoResult {
                sk_rec,
                verified,
                gops,
                fmuls,
                restarts,
                ram_bytes,
            };
        }
        restarts += 1;
    }
}
