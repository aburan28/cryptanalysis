//! Matched `cyclefree_pollard_rho` baseline (Brent cycle detection with deterministic
//! r-additive step table on <G>) using the exact same F_p multiplication counter (`FPM`).

use std::time::Instant;

use crate::curve::{mod_add, mod_inv, mod_mul, mod_sub, Curve, Point};
use crate::field::Tower;

#[derive(Clone, Debug)]
pub struct RhoResult {
    #[cfg(test)]
    pub recovered_x: Option<u128>,
    pub verified: bool,
    pub rho_fpm: u64,
    pub wall_ns: u64,
}

fn xorshift64(state: &mut u64) -> u64 {
    let mut x = *state;
    x ^= x << 13;
    x ^= x >> 7;
    x ^= x << 17;
    *state = x;
    x
}

fn bucket(p: Point) -> usize {
    match p {
        Point::Inf => 0,
        Point::Aff(x, _) => {
            let h = x
                .c0
                .a0
                .wrapping_mul(31)
                .wrapping_add(x.c0.a1.wrapping_mul(17))
                .wrapping_add(x.c1.a0.wrapping_mul(13))
                .wrapping_add(x.c1.a1.wrapping_mul(7))
                .wrapping_add(x.c2.a0.wrapping_mul(5))
                .wrapping_add(x.c2.a1.wrapping_mul(3));
            (h as usize) & 15
        }
    }
}

pub fn solve_cyclefree_pollard_rho(
    t: &mut Tower,
    e: Curve,
    g: Point,
    q: Point,
    r: u128,
    seed: u64,
) -> RhoResult {
    let t0 = Instant::now();
    t.reset_fpm();
    let mut rng = seed.wrapping_add(0x517cc1b727220a95);
    let mut restarts = 0usize;

    // Build deterministic r-additive step table of 16 points S_k = [u_k]G + [v_k]Q
    let k_tab = 16usize;
    let mut tab_u = vec![0u128; k_tab];
    let mut tab_v = vec![0u128; k_tab];
    let mut tab_p = vec![Point::Inf; k_tab];
    for k in 0..k_tab {
        let u = (xorshift64(&mut rng) as u128) % r;
        let v = (xorshift64(&mut rng) as u128) % r;
        tab_u[k] = u;
        tab_v[k] = v;
        let ug = e.scalar_mul(t, u, g);
        let vq = e.scalar_mul(t, v, q);
        tab_p[k] = e.add(t, ug, vq);
    }

    let step = |t: &mut Tower, p: Point, a: u128, b: u128| -> (Point, u128, u128) {
        let idx = bucket(p);
        let np = e.add(t, p, tab_p[idx]);
        let na = mod_add(a, tab_u[idx], r);
        let nb = mod_add(b, tab_v[idx], r);
        (np, na, nb)
    };

    let max_restarts = 32usize;
    while restarts < max_restarts {
        let a0 = (xorshift64(&mut rng) as u128) % r;
        let b0 = (xorshift64(&mut rng) as u128) % r;
        let p_a = e.scalar_mul(t, a0, g);
        let p_b = e.scalar_mul(t, b0, q);
        let mut x_pt = e.add(t, p_a, p_b);
        let mut a = a0;
        let mut b = b0;

        // Brent cycle detection (no wasted tortoise steps!)
        let mut power = 1usize;
        let mut lam = 1usize;
        let mut tort_pt = x_pt;
        let mut tort_a = a;
        let mut tort_b = b;

        let max_steps = (r as usize).max(1000) * 16;
        let mut step_count = 0usize;
        while step_count < max_steps {
            let (nx, na, nb) = step(t, x_pt, a, b);
            x_pt = nx;
            a = na;
            b = nb;
            step_count += 1;
            if x_pt == tort_pt {
                let da = mod_sub(a, tort_a, r);
                let db = mod_sub(tort_b, b, r);
                if db != 0 {
                    let x_rec = mod_mul(da, mod_inv(db, r), r);
                    let rho_fpm = t.fpm;
                    let ok = e.scalar_mul(t, x_rec, g) == q;
                    return RhoResult {
                        #[cfg(test)]
                        recovered_x: Some(x_rec),
                        verified: ok,
                        rho_fpm,
                        wall_ns: t0.elapsed().as_nanos() as u64,
                    };
                }
                break; // degenerate collision, restart with fresh offset
            }
            if lam == power {
                tort_pt = x_pt;
                tort_a = a;
                tort_b = b;
                power *= 2;
                lam = 0;
            }
            lam += 1;
        }
        restarts += 1;
    }

    RhoResult {
        #[cfg(test)]
        recovered_x: None,
        verified: false,
        rho_fpm: t.fpm,
        wall_ns: t0.elapsed().as_nanos() as u64,
    }
}
