//! Live ECDLP solvers:
//! 1. `solve_neg_rho_w16`: matched cold `<-1>`-Pollard rho (`W = 16` Teske adding walk on `{P, -P}`
//!    with Wiener--Zuccherato fruitless-2-cycle escape).
//! 2. `solve_halving_step_rho`: Pollard walk on `{P, -P}` mixing coordinate-only `half(P)` steps.
//! 3. `solve_halving_chain_bsgs`: `O(sqrt(N))` baby-step table `[j]G` + coordinate-only `half^t(Q)` giant steps.
//! 4. `solve_even_kummer_2sylow_ph`: live `2^e`-Sylow Kummer + halving Pohlig--Hellman control.

use std::collections::HashMap;
use std::time::Instant;

use crate::ec::{Curve, Point, halve_point_oracle, halve_unique_prime_order};
use crate::fp::{OpCounters, add_mod, gcd_u64, inv_mod, inv_mod_opt, mul_mod, neg_mod, sub_mod};
use crate::prng::SplitMix64;

#[derive(Clone, Debug)]
pub struct SolveOutcome {
    pub k_rec: u64,
    pub verified: bool,
    pub group_ops: u64,
    pub fmul: u64,
    pub finv: u64,
    pub fmul_eq: u64,
    pub wall_ns: u64,
    pub restarts: u32,
    pub table_entries: usize,
    pub halving_steps: u64,
}

#[derive(Clone, Copy)]
pub struct DlpInstance<'a> {
    pub curve: &'a Curve,
    pub g: Point,
    pub q: Point,
    pub order: u64,
}

#[derive(Clone, Copy)]
struct WalkState {
    pt: Point,
    a: u64,
    b: u64,
}

fn solve_linear_mod(inst: &DlpInstance<'_>, s1: WalkState, s2: WalkState) -> Option<u64> {
    let da = sub_mod(s1.a, s2.a, inst.order);
    let db = sub_mod(s2.b, s1.b, inst.order);
    if db == 0 {
        return None;
    }
    let d = gcd_u64(db, inst.order);
    if d == 1 {
        let inv = inv_mod(db, inst.order);
        let k = mul_mod(da, inv, inst.order);
        if inst.curve.mul(inst.g, k) == inst.q {
            return Some(k);
        }
        return None;
    }
    if !da.is_multiple_of(d) || d > 128 {
        return None;
    }
    let m = inst.order / d;
    let inv = inv_mod_opt(db / d, m)?;
    let k0 = mul_mod(da / d, inv, m);
    for j in 0..d {
        let cand = k0 + j * m;
        if inst.curve.mul(inst.g, cand) == inst.q {
            return Some(cand);
        }
    }
    None
}

fn partition_of(pt: Point, width: usize) -> usize {
    match pt {
        Point::Inf => 0,
        Point::Aff(x, _) => {
            let h = x.wrapping_mul(0x9e37_79b9_7f4a_7c15) ^ (x >> 17);
            (h as usize) % width
        }
    }
}

/// Matched cold `<-1>`-Pollard rho (`W = 16` Teske adding walk on `{P, -P}`) with
/// Wiener--Zuccherato fruitless-2-cycle escape and Brent cycle detection.
pub fn solve_neg_rho_w16(
    curve: &Curve,
    g: Point,
    q: Point,
    order: u64,
    width: usize,
    rng: &mut SplitMix64,
) -> SolveOutcome {
    let inst = DlpInstance { curve, g, q, order };
    let t0 = Instant::now();
    let mut c = OpCounters::default();
    if q == Point::Inf {
        return SolveOutcome {
            k_rec: 0,
            verified: true,
            group_ops: 0,
            fmul: 0,
            finv: 0,
            fmul_eq: 0,
            wall_ns: t0.elapsed().as_nanos() as u64,
            restarts: 0,
            table_entries: width,
            halving_steps: 0,
        };
    }

    let build_steps = |rng: &mut SplitMix64| -> Vec<(Point, u64, u64)> {
        let mut steps = Vec::with_capacity(width);
        for _ in 0..width {
            let ca = rng.gen_range_1(order);
            let cb = rng.gen_range_1(order);
            let mut pt = curve.add(curve.mul(g, ca), curve.mul(q, cb));
            if pt == Point::Inf {
                pt = g;
            }
            steps.push((pt, ca, cb));
        }
        steps
    };

    let mut steps = build_steps(rng);
    let mut restarts = 0u32;

    loop {
        let step_fn = |st: WalkState, c: &mut OpCounters| -> WalkState {
            let base_idx = partition_of(st.pt, width);
            for offset in 0..width {
                let idx = (base_idx + offset) % width;
                let (sp, ca, cb) = steps[idx];
                let nxt = curve.add_c(st.pt, sp, c);
                let (can, sign) = curve.canonical_neg(nxt);
                // Wiener--Zuccherato fruitless-2-cycle escape: avoid sign < 0 returning to same partition.
                if sign < 0 && partition_of(can, width) == base_idx && offset + 1 < width {
                    continue;
                }
                let mut na = add_mod(st.a, ca, order);
                let mut nb = add_mod(st.b, cb, order);
                if sign < 0 {
                    na = neg_mod(na, order);
                    nb = neg_mod(nb, order);
                }
                return WalkState {
                    pt: can,
                    a: na,
                    b: nb,
                };
            }
            unreachable!("width > 0")
        };

        let a0 = rng.gen_range_1(order);
        let b0 = rng.gen_range_1(order);
        let raw0 = curve.add_c(curve.mul_c(g, a0, &mut c), curve.mul_c(q, b0, &mut c), &mut c);
        let (p0, s0) = curve.canonical_neg(raw0);
        let mut tort = WalkState {
            pt: p0,
            a: if s0 < 0 { neg_mod(a0, order) } else { a0 },
            b: if s0 < 0 { neg_mod(b0, order) } else { b0 },
        };
        let mut hare = step_fn(tort, &mut c);
        let mut power = 1u64;
        let mut lam = 1u64;
        let max_steps = (40.0 * (order as f64).sqrt()).max(256.0) as u64;
        let mut steps_taken = 0u64;

        while tort.pt != hare.pt && steps_taken < max_steps {
            if power == lam {
                tort = hare;
                power <<= 1;
                lam = 0;
            }
            hare = step_fn(hare, &mut c);
            lam += 1;
            steps_taken += 1;
        }

        if tort.pt == hare.pt
            && let Some(k) = solve_linear_mod(&inst, tort, hare)
        {
            return SolveOutcome {
                k_rec: k,
                verified: curve.mul(g, k) == q,
                group_ops: c.group_ops,
                fmul: c.fmul,
                finv: c.finv,
                fmul_eq: c.fmul_eq(),
                wall_ns: t0.elapsed().as_nanos() as u64,
                restarts,
                table_entries: width,
                halving_steps: 0,
            };
        }
        restarts += 1;
        steps = build_steps(rng);
        assert!(restarts < 64, "neg_rho_w16 exceeded max restarts");
    }
}

/// Pollard walk on `{P, -P}` mixing coordinate-only `half(P)` steps (`half_partitions` of `width`)
/// with Teske adding steps (`width - half_partitions`). Requires odd prime `order`.
pub fn solve_halving_step_rho(
    curve: &Curve,
    g: Point,
    q: Point,
    order: u64,
    width: usize,
    half_partitions: usize,
    rng: &mut SplitMix64,
) -> SolveOutcome {
    assert!(!order.is_multiple_of(2), "halving_step_rho requires odd order");
    let inst = DlpInstance { curve, g, q, order };
    let t0 = Instant::now();
    let mut c = OpCounters::default();
    let inv2 = (order + 1) >> 1;
    let add_count = width - half_partitions;
    assert!(add_count >= 2 && half_partitions >= 1);

    let build_adds = |rng: &mut SplitMix64| -> Vec<(Point, u64, u64)> {
        let mut add_steps = Vec::with_capacity(add_count);
        for _ in 0..add_count {
            let ca = rng.gen_range_1(order);
            let cb = rng.gen_range_1(order);
            let mut pt = curve.add(curve.mul(g, ca), curve.mul(q, cb));
            if pt == Point::Inf {
                pt = g;
            }
            add_steps.push((pt, ca, cb));
        }
        add_steps
    };

    let mut add_steps = build_adds(rng);
    let mut halving_steps = 0u64;
    let mut oracle_rng = SplitMix64::new(rng.next_u64());
    let mut restarts = 0u32;

    loop {
        let mut step_fn = |st: WalkState, c: &mut OpCounters| -> WalkState {
            let base_idx = partition_of(st.pt, width);
            if base_idx < half_partitions && st.pt != Point::Inf {
                halving_steps += 1;
                // Strictly coordinate-only halving oracle: NO knowledge of `order` or `k`.
                let h = halve_unique_prime_order(curve, st.pt, &mut oracle_rng, c);
                let (can, sign) = curve.canonical_neg(h);
                let mut na = mul_mod(st.a, inv2, order);
                let mut nb = mul_mod(st.b, inv2, order);
                if sign < 0 {
                    na = neg_mod(na, order);
                    nb = neg_mod(nb, order);
                }
                return WalkState {
                    pt: can,
                    a: na,
                    b: nb,
                };
            }
            for offset in 0..add_count {
                let aidx = (base_idx.saturating_sub(half_partitions) + offset) % add_count;
                let (sp, ca, cb) = add_steps[aidx];
                let nxt = curve.add_c(st.pt, sp, c);
                let (can, sign) = curve.canonical_neg(nxt);
                if sign < 0 && partition_of(can, width) == base_idx && offset + 1 < add_count {
                    continue;
                }
                let mut na = add_mod(st.a, ca, order);
                let mut nb = add_mod(st.b, cb, order);
                if sign < 0 {
                    na = neg_mod(na, order);
                    nb = neg_mod(nb, order);
                }
                return WalkState {
                    pt: can,
                    a: na,
                    b: nb,
                };
            }
            unreachable!("add_count >= 2")
        };

        let a0 = rng.gen_range_1(order);
        let b0 = rng.gen_range_1(order);
        let raw0 = curve.add_c(curve.mul_c(g, a0, &mut c), curve.mul_c(q, b0, &mut c), &mut c);
        let (p0, s0) = curve.canonical_neg(raw0);
        let mut tort = WalkState {
            pt: p0,
            a: if s0 < 0 { neg_mod(a0, order) } else { a0 },
            b: if s0 < 0 { neg_mod(b0, order) } else { b0 },
        };
        let mut hare = step_fn(tort, &mut c);
        let mut power = 1u64;
        let mut lam = 1u64;
        let max_steps = (40.0 * (order as f64).sqrt()).max(256.0) as u64;
        let mut steps_taken = 0u64;

        while tort.pt != hare.pt && steps_taken < max_steps {
            if power == lam {
                tort = hare;
                power <<= 1;
                lam = 0;
            }
            hare = step_fn(hare, &mut c);
            lam += 1;
            steps_taken += 1;
        }

        if tort.pt == hare.pt
            && let Some(k) = solve_linear_mod(&inst, tort, hare)
        {
            return SolveOutcome {
                k_rec: k,
                verified: curve.mul(g, k) == q,
                group_ops: c.group_ops,
                fmul: c.fmul,
                finv: c.finv,
                fmul_eq: c.fmul_eq(),
                wall_ns: t0.elapsed().as_nanos() as u64,
                restarts,
                table_entries: add_count,
                halving_steps,
            };
        }
        restarts += 1;
        add_steps = build_adds(rng);
        assert!(restarts < 64, "halving_step_rho exceeded max restarts");
    }
}

/// Halving-chain BSGS (`O(sqrt(N))` RAM & ops):
/// Precomputes `m = ceil(sqrt(N/2))` negation-canonical baby steps `[j]G`, then walks
/// coordinate-only halvings `Q_t = half^t(Q + s G)` until collision with the table.
pub fn solve_halving_chain_bsgs(
    curve: &Curve,
    g: Point,
    q: Point,
    order: u64,
    rng: &mut SplitMix64,
) -> SolveOutcome {
    assert!(!order.is_multiple_of(2), "halving_chain_bsgs requires odd order");
    let t0 = Instant::now();
    let mut c = OpCounters::default();
    let m = (((order as f64) / 2.0).sqrt().ceil() as u64).max(2);

    let mut table: HashMap<Point, (u64, i8)> = HashMap::with_capacity(m as usize + 1);
    let mut cur = Point::Inf;
    for j in 0..m {
        let (can, s) = curve.canonical_neg(cur);
        table.entry(can).or_insert((j, s));
        cur = curve.add_c(cur, g, &mut c);
    }

    let mut shift = 0u64;
    let mut base_q = q;
    let mut halving_steps = 0u64;
    let mut restarts = 0u32;

    loop {
        let mut cur_q = base_q;
        let mut pow2 = 1u64;
        let max_t = 4 * m + 16;
        for t in 0..max_t {
            let (can_q, sq) = curve.canonical_neg(cur_q);
            if let Some(&(j, sj)) = table.get(&can_q) {
                let signed_j = if sq == sj { j } else { neg_mod(j, order) };
                let ks = mul_mod(signed_j, pow2, order);
                let k = sub_mod(ks, shift % order, order);
                if curve.mul(g, k) == q {
                    return SolveOutcome {
                        k_rec: k,
                        verified: true,
                        group_ops: c.group_ops,
                        fmul: c.fmul,
                        finv: c.finv,
                        fmul_eq: c.fmul_eq(),
                        wall_ns: t0.elapsed().as_nanos() as u64,
                        restarts,
                        table_entries: table.len(),
                        halving_steps,
                    };
                }
            }
            halving_steps += 1;
            cur_q = halve_unique_prime_order(curve, cur_q, rng, &mut c);
            pow2 = add_mod(pow2, pow2, order);
            if cur_q == base_q && t > 0 {
                break;
            }
        }
        restarts += 1;
        let delta = rng.gen_range_1(order);
        shift = add_mod(shift, delta, order);
        base_q = curve.add_c(base_q, curve.mul_c(g, delta, &mut c), &mut c);
        assert!(restarts < 64, "halving_chain_bsgs exceeded max shifts");
    }
}

/// Live `2^e`-Sylow Kummer + Halving Pohlig--Hellman solver on cyclic even-order `E(F_p)` (`N = 2^e * r`).
pub fn solve_even_kummer_2sylow_ph(
    inst: &DlpInstance<'_>,
    e1: u64,
    two_val: u32,
    rho_width: usize,
    rng: &mut SplitMix64,
) -> (SolveOutcome, u64) {
    let t0 = Instant::now();
    let mut c = OpCounters::default();
    let neg_g = inst.curve.neg(inst.g);
    let mut cur = inst.q;
    let mut k0 = 0u64;
    let mut halving_steps = 0u64;

    for j in 0..two_val {
        let d = inst.curve.kummer_delta_c(e1, cur, &mut c);
        let bit = u64::from(d == -1);
        k0 |= bit << j;
        if j + 1 < two_val {
            let even_pt = if bit == 1 {
                inst.curve.add_c(cur, neg_g, &mut c)
            } else {
                cur
            };
            halving_steps += 1;
            let h = halve_point_oracle(inst.curve, even_pt, rng, &mut c, false);
            assert_eq!(h.halves.len(), 2, "even-order cyclic 2-Sylow point must have 2 halves");
            cur = h.halves[0];
        }
    }

    let shift = 1u64 << two_val;
    let r = inst.order / shift;
    let g_sub = inst.curve.mul_c(inst.g, shift, &mut c);
    let q_sub = inst.curve.add_c(
        inst.q,
        inst.curve.neg(inst.curve.mul_c(inst.g, k0, &mut c)),
        &mut c,
    );
    let sub_out = solve_neg_rho_w16(inst.curve, g_sub, q_sub, r, rho_width, rng);

    let k_rec = k0 + (sub_out.k_rec << two_val);
    let verified = inst.curve.mul(inst.g, k_rec) == inst.q;
    let total_fmul = c.fmul + sub_out.fmul;
    let total_finv = c.finv + sub_out.finv;
    let outcome = SolveOutcome {
        k_rec,
        verified,
        group_ops: c.group_ops + sub_out.group_ops,
        fmul: total_fmul,
        finv: total_finv,
        fmul_eq: total_fmul + 10 * total_finv,
        wall_ns: t0.elapsed().as_nanos() as u64,
        restarts: sub_out.restarts,
        table_entries: sub_out.table_entries,
        halving_steps,
    };
    (outcome, k0)
}
