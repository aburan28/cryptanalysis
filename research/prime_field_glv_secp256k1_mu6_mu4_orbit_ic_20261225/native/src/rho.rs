//! Canonical-orbit W=16 Pollard rho (O(1) RAM, Brent cycle detection + Teske mixed
//! adding/doubling walk + deterministic fruitless-cycle escape) supporting Raw (c=1),
//! Mu2 (c=2), Mu4 (c=4), and Mu6 (c=6).

use std::time::Instant;

use crate::curve::{Curve, OpCounts, OrbitMode, Point};
use crate::field::{add_mod, inv_mod, mul_mod, sub_mod, SplitMix64};

#[allow(dead_code)]
#[derive(Clone, Copy, Debug)]
pub struct RhoResult {
    pub recovered_k: u64,
    pub verified: bool,
    pub ops: u64,
    pub fmul: u64,
    pub ram_bytes: u64,
    pub wall_ns: u64,
    pub fruitless_escapes: u64,
}

#[derive(Clone, Copy)]
struct WalkState {
    pt: Point,
    a: u64,
    b: u64,
}

#[inline]
fn branch_idx(pt: Point, width: usize) -> usize {
    match pt {
        Point::Inf => 0,
        Point::Affine(x, y) => {
            let mut h = x.wrapping_mul(0x9e37_79b9_7f4a_7c15) ^ y.wrapping_mul(0xbf58_476d_1ce4_e5b9);
            h ^= h >> 33;
            h = h.wrapping_mul(0xff51_afd7_ed55_8ccd);
            h ^= h >> 33;
            (h as usize) % width
        }
    }
}

fn build_walk_table(curve: &Curve, q: Point, width: usize, rng: &mut SplitMix64) -> Vec<WalkState> {
    let mut table: Vec<WalkState> = Vec::with_capacity(width);
    for _ in 0..width {
        let u = rng.gen_nonzero(curve.n);
        let v = rng.gen_nonzero(curve.n);
        let p_u = curve.scalar_mul(u, curve.g);
        let p_v = curve.scalar_mul(v, q);
        let r = curve.add(p_u, p_v);
        table.push(WalkState { pt: r, a: u, b: v });
    }
    table
}

/// Solve Q = [k]G using W=16 canonical-orbit Pollard rho (Teske mixed walk: 14 adding + 2 doubling
/// branches, Brent cycle detection, and table refresh on rare fruitless cycles).
pub fn pollard_rho_orbit(
    curve: &Curve,
    q: Point,
    mode: OrbitMode,
    width: usize,
    rng: &mut SplitMix64,
) -> RhoResult {
    let t0 = Instant::now();
    let mut cnt = OpCounts::default();
    let mut fruitless_escapes = 0u64;

    let dbl_branches = if mode == OrbitMode::Raw { 0usize } else { 2usize.min(width / 4) };
    let ram_bytes = ((width + 4) * std::mem::size_of::<WalkState>()) as u64;

    for _attempt in 0..128 {
        let table = build_walk_table(curve, q, width, rng);

        let step = |st: WalkState, cnt: &mut OpCounts| -> WalkState {
            let j = if st.pt == Point::Inf {
                dbl_branches
            } else {
                branch_idx(st.pt, width)
            };
            if j < dbl_branches {
                let d_pt = curve.dbl_counted(st.pt, cnt);
                let (dc_pt, dmult) = curve.canonicalize(d_pt, mode);
                return WalkState {
                    pt: dc_pt,
                    a: mul_mod(add_mod(st.a, st.a, curve.n), dmult, curve.n),
                    b: mul_mod(add_mod(st.b, st.b, curve.n), dmult, curve.n),
                };
            }
            let r = table[j];
            let raw_pt = curve.add_counted(st.pt, r.pt, cnt);
            let raw_a = add_mod(st.a, r.a, curve.n);
            let raw_b = add_mod(st.b, r.b, curve.n);
            let (c_pt, mult) = curve.canonicalize(raw_pt, mode);
            let mut next = WalkState {
                pt: c_pt,
                a: mul_mod(raw_a, mult, curve.n),
                b: mul_mod(raw_b, mult, curve.n),
            };
            // Deterministic 1/W-gated 2-cycle escape (strictly Markovian on st.pt).
            if mode != OrbitMode::Raw && branch_idx(next.pt, width) == j {
                let check_pt = curve.add_counted(next.pt, r.pt, cnt);
                let (check_c, _) = curve.canonicalize(check_pt, mode);
                if check_c == st.pt || next.pt == st.pt {
                    let d_pt = curve.dbl_counted(st.pt, cnt);
                    let (dc_pt, dmult) = curve.canonicalize(d_pt, mode);
                    next = WalkState {
                        pt: dc_pt,
                        a: mul_mod(add_mod(st.a, st.a, curve.n), dmult, curve.n),
                        b: mul_mod(add_mod(st.b, st.b, curve.n), dmult, curve.n),
                    };
                }
            }
            next
        };

        let a0 = rng.gen_nonzero(curve.n);
        let b0 = rng.gen_nonzero(curve.n);
        let p0 = curve.add(curve.scalar_mul(a0, curve.g), curve.scalar_mul(b0, q));
        let (cp0, m0) = curve.canonicalize(p0, mode);
        let mut tortoise = WalkState {
            pt: cp0,
            a: mul_mod(a0, m0, curve.n),
            b: mul_mod(b0, m0, curve.n),
        };
        let mut hare = step(tortoise, &mut cnt);
        let mut power = 1u64;
        let mut lam = 1u64;

        let max_steps = curve.n.clamp(256, 1 << 34) * 4;
        let mut steps_this_try = 0u64;
        while tortoise.pt != hare.pt && steps_this_try < max_steps {
            if power == lam {
                tortoise = hare;
                power <<= 1;
                lam = 0;
            }
            hare = step(hare, &mut cnt);
            lam += 1;
            steps_this_try += 1;
        }

        if tortoise.pt == hare.pt {
            let db = sub_mod(tortoise.b, hare.b, curve.n);
            if db != 0 {
                let da = sub_mod(hare.a, tortoise.a, curve.n);
                if let Some(inv_db) = inv_mod(db, curve.n) {
                    let k_rec = mul_mod(da, inv_db, curve.n);
                    if curve.scalar_mul(k_rec, curve.g) == q {
                        return RhoResult {
                            recovered_k: k_rec,
                            verified: true,
                            ops: cnt.group_ops,
                            fmul: cnt.fmul,
                            ram_bytes,
                            wall_ns: t0.elapsed().as_nanos() as u64,
                            fruitless_escapes,
                        };
                    }
                }
            }
            fruitless_escapes += 1;
        } else {
            fruitless_escapes += 1;
        }
    }

    RhoResult {
        recovered_k: 0,
        verified: false,
        ops: cnt.group_ops,
        fmul: cnt.fmul,
        ram_bytes,
        wall_ns: t0.elapsed().as_nanos() as u64,
        fruitless_escapes,
    }
}
