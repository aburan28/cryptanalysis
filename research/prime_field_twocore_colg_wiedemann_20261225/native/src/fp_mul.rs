//! Panel 3: Matched F_p^* multiplicative smooth-base index calculus positive control
//! over safe primes p = 2q + 1 (24..34b), reusing the IDENTICAL streaming 2-core +
//! sparse Wiedemann col_G-pivot solver, plus matched order-q Pollard rho.

use std::collections::HashSet;

use crate::field::{
    add_mod, first_primes, inv_mod, is_prime_u64, isqrt_u64, mul_mod, neg_mod, pow_mod, sub_mod,
    SplitMix64,
};
use crate::wiedemann::{
    all_core_components_have_enough_rows, peel_twocore, solve_full_saturation_streaming,
    solve_twocore_streaming, RelRow,
};

#[derive(Clone, Copy, Debug)]
pub struct SafePrimeGroup {
    pub p: u64,
    pub q: u64,
    pub g: u64,
}

/// Deterministically generate `count` safe primes p = 2q + 1 at exact bit length `bits`,
/// with generator `g` of the order-q quadratic-residue subgroup.
pub fn generate_safe_primes(bits: u32, count: usize, seed: u64) -> Vec<SafePrimeGroup> {
    let mut rng = SplitMix64::new(seed ^ ((bits as u64) << 32));
    let q_bits = bits - 1;
    let q_lo = 1u64 << (q_bits - 1);
    let q_mask = (1u64 << (q_bits - 1)) - 1;
    let mut out = Vec::with_capacity(count);
    let mut used = Vec::new();

    while out.len() < count {
        let mut q = (q_lo | (rng.next_u64() & q_mask)) | 1;
        loop {
            if is_prime_u64(q) {
                let p = 2 * q + 1;
                if (p >> (bits - 1)) == 1 && is_prime_u64(p) && !used.contains(&p) {
                    // Any quadratic residue != 1 has exact order q in F_p^*.
                    let mut g = 2u64;
                    let g_qr = loop {
                        let cand = mul_mod(g, g, p);
                        if cand != 1 && pow_mod(cand, q, p) == 1 {
                            break cand;
                        }
                        g += 1;
                    };
                    used.push(p);
                    out.push(SafePrimeGroup { p, q, g: g_qr });
                    break;
                }
            }
            q += 2;
            if q >= (1u64 << q_bits) {
                q = q_lo | 1;
            }
        }
    }
    out
}

/// Factor `val` over `fb_primes` by trial division, returning `(exponents, div_ops)` if smooth.
fn trial_factor_smooth(mut val: u64, fb_primes: &[u64]) -> (Option<Vec<(usize, u64)>>, u64) {
    let mut ops = 0u64;
    if val == 0 {
        return (None, 0);
    }
    let mut exps = Vec::new();
    for (idx, &pr) in fb_primes.iter().enumerate() {
        ops += 1;
        if val.is_multiple_of(pr) {
            let mut e = 0u64;
            while val.is_multiple_of(pr) {
                val /= pr;
                e += 1;
                ops += 1;
            }
            exps.push((idx, e));
            if val == 1 {
                return (Some(exps), ops);
            }
        }
        if pr * pr > val {
            // Remaining factor is prime; check if it lies in fb_primes via binary search.
            ops += 1;
            if let Ok(pos) = fb_primes.binary_search(&val) {
                exps.push((pos, 1));
                return (Some(exps), ops);
            }
            return (None, ops);
        }
    }
    if val == 1 {
        (Some(exps), ops)
    } else {
        (None, ops)
    }
}

#[derive(Clone, Debug)]
pub struct FpMulArmResult {
    pub stop_relations: usize,
    pub active_fb_cols: usize,
    pub trials: u64,
    pub mul_ops: u64,
    pub div_ops: u64,
    pub total_ops: u64,
    pub la_matvecs: u64,
    pub la_fn_ops: u64,
    pub recovered_k: u64,
    pub verified: bool,
}

#[derive(Clone, Debug)]
pub struct FpMulPairedResult {
    pub full_sat: FpMulArmResult,
    pub twocore: FpMulArmResult,
}

/// Run paired F_p^* smooth-base IC (`full_saturation` vs `twocore_colg_wiedemann`)
/// on identical smooth-relation streams.
///
/// Relation convention in the order-q QR subgroup (note p = 2q + 1 => every x^2 is in <g>!):
/// For x = g^a * h^{-b} mod p, if x = prod p_i^{e_i}, squaring eliminates the Legendre sign:
///   g^{2a} * h^{-2b} = prod (p_i^2)^{e_i}  in <g> (order q)
///   ==> (2a)*1 - (2b)*k + sum (-e_i)*dlog_g(p_i^2) == 0 (mod q)!
pub fn run_fp_mul_paired_ic(
    grp: &SafePrimeGroup,
    fb_size: usize,
    h: u64,
    true_k: u64,
    seed: u64,
) -> Option<FpMulPairedResult> {
    let fb_primes = first_primes(fb_size);
    let p = grp.p;
    let q = grp.q;
    let mut rng = SplitMix64::new(seed);

    let inv_h = inv_mod(h, p)?;
    // Walk multipliers: S_t = g^{da_t} * h^{-db_t} mod p so each step is 1 mul_mod!
    const WALK_STEPS: usize = 16;
    let mut step_da = [0u64; WALK_STEPS];
    let mut step_db = [0u64; WALK_STEPS];
    let mut step_val = [1u64; WALK_STEPS];
    let mut mul_ops = 0u64;
    for t in 0..2 {
        let da = rng.next_nonzero_mod(q);
        let db = rng.next_nonzero_mod(q);
        step_da[t] = da;
        step_db[t] = db;
        step_val[t] = mul_mod(pow_mod(grp.g, da, p), pow_mod(inv_h, db, p), p);
        mul_ops += 64;
    }
    for t in 2..WALK_STEPS {
        let i1 = t - 1;
        let i2 = if t == 2 { 0 } else { rng.next_usize(t) };
        step_da[t] = add_mod(step_da[i1], step_da[i2], q);
        step_db[t] = add_mod(step_db[i1], step_db[i2], q);
        step_val[t] = mul_mod(step_val[i1], step_val[i2], p);
        mul_ops += 1;
    }

    let mut cur_a = step_da[WALK_STEPS - 1];
    let mut cur_b = step_db[WALK_STEPS - 1];
    let mut cur_val = step_val[WALK_STEPS - 1];

    let mut stream: Vec<RelRow> = Vec::new();
    let mut cum_trials: Vec<u64> = Vec::new();
    let mut cum_muls: Vec<u64> = Vec::new();
    let mut cum_divs: Vec<u64> = Vec::new();
    let mut seen_fb = vec![false; fb_size];
    let mut seen_ab: HashSet<(u64, u64)> = HashSet::new();
    let mut covered = 0usize;
    let mut extra_after_cover = 0usize;
    let mut trials = 0u64;
    let mut div_ops = 0u64;

    let max_trials = 25_000_000u64;
    while trials < max_trials {
        let idx = rng.next_usize(WALK_STEPS);
        cur_val = mul_mod(cur_val, step_val[idx], p);
        cur_a = add_mod(cur_a, step_da[idx], q);
        cur_b = add_mod(cur_b, step_db[idx], q);
        mul_ops += 1;
        trials += 1;
        if cur_b == 0 {
            continue;
        }
        let canon_ab = if cur_b <= q / 2 {
            (cur_a, cur_b)
        } else {
            (neg_mod(cur_a, q), neg_mod(cur_b, q))
        };
        if !seen_ab.insert(canon_ab) {
            continue;
        }
        let (maybe_exps, d_ops) = trial_factor_smooth(cur_val, &fb_primes);
        div_ops += d_ops;
        if let Some(exps) = maybe_exps {
            // Square both sides in F_p^* so every factor p_i^2 lies strictly in <g> (order q):
            // (2*cur_a)*1 - (2*cur_b)*k + sum (-e_i)*dlog_g(p_i^2) == 0 (mod q).
            let cg = add_mod(cur_a, cur_a, q);
            let cq = add_mod(cur_b, cur_b, q);
            let fb_entries: Vec<(usize, u64)> = exps
                .into_iter()
                .map(|(col, e)| (col, neg_mod(e % q, q)))
                .collect();
            let rel = RelRow::normalized(fb_entries, cg, cq, q);
            for &(c, _) in &rel.fb {
                if !seen_fb[c] {
                    seen_fb[c] = true;
                    covered += 1;
                }
            }
            stream.push(rel);
            cum_trials.push(trials);
            cum_muls.push(mul_ops);
            cum_divs.push(div_ops);

            if covered == fb_size && stream.len() > fb_size {
                extra_after_cover += 1;
                if extra_after_cover == 1 || extra_after_cover.is_multiple_of(8) {
                    let pchk = peel_twocore(&stream, fb_size);
                    if all_core_components_have_enough_rows(&stream, &pchk, fb_size)
                        && pchk.core_rows.len() > pchk.core_cols.len() + 16
                    {
                        break;
                    }
                }
            }
        }
    }

    // Use arity_hint = 0 (general hypergraph peeling) so variable-weight F_p* smooth relations
    // use exact iterative 2-core leaf-peeling + sparse Wiedemann!
    let tw = solve_twocore_streaming(&stream, fb_size, 0, q, true_k, seed ^ 0x3333, true)?;
    let fs = solve_full_saturation_streaming(&stream, fb_size, q, true_k, seed ^ 0x4444)?;

    let tw_idx = tw.stop_relations - 1;
    let fs_idx = fs.stop_relations - 1;

    let tw_ver = pow_mod(grp.g, tw.recovered_k, p) == h;
    let fs_ver = pow_mod(grp.g, fs.recovered_k, p) == h;

    Some(FpMulPairedResult {
        full_sat: FpMulArmResult {
            stop_relations: fs.stop_relations,
            active_fb_cols: fs.active_fb_cols,
            trials: cum_trials[fs_idx],
            mul_ops: cum_muls[fs_idx],
            div_ops: cum_divs[fs_idx],
            total_ops: cum_muls[fs_idx] + cum_divs[fs_idx],
            la_matvecs: fs.matvecs,
            la_fn_ops: fs.fn_ops,
            recovered_k: fs.recovered_k,
            verified: fs_ver,
        },
        twocore: FpMulArmResult {
            stop_relations: tw.stop_relations,
            active_fb_cols: tw.active_fb_cols,
            trials: cum_trials[tw_idx],
            mul_ops: cum_muls[tw_idx],
            div_ops: cum_divs[tw_idx],
            total_ops: cum_muls[tw_idx] + cum_divs[tw_idx],
            la_matvecs: tw.matvecs,
            la_fn_ops: tw.fn_ops,
            recovered_k: tw.recovered_k,
            verified: tw_ver,
        },
    })
}

/// Matched r-adding Pollard rho in the order-q subgroup of F_p^*.
#[derive(Clone, Debug)]
pub struct FpMulRhoResult {
    pub mul_ops: u64,
    pub recovered_k: u64,
    pub verified: bool,
}

pub fn solve_fp_mul_pollard_rho(
    grp: &SafePrimeGroup,
    h: u64,
    r_steps: usize,
    seed: u64,
) -> Option<FpMulRhoResult> {
    let p = grp.p;
    let q = grp.q;
    let mut rng = SplitMix64::new(seed);
    let mut mul_ops = 0u64;
    let max_steps = (isqrt_u64(q) * 20).max(512);

    for _ in 0..16 {
        let mut sa = Vec::with_capacity(r_steps);
        let mut sb = Vec::with_capacity(r_steps);
        let mut sv = Vec::with_capacity(r_steps);
        for _ in 0..2.min(r_steps) {
            let a = rng.next_nonzero_mod(q);
            let b = rng.next_nonzero_mod(q);
            sa.push(a);
            sb.push(b);
            sv.push(mul_mod(pow_mod(grp.g, a, p), pow_mod(h, b, p), p));
            mul_ops += 64;
        }
        for t in 2..r_steps {
            let i1 = t - 1;
            let i2 = if t == 2 { 0 } else { rng.next_usize(t) };
            sa.push(add_mod(sa[i1], sa[i2], q));
            sb.push(add_mod(sb[i1], sb[i2], q));
            sv.push(mul_mod(sv[i1], sv[i2], p));
            mul_ops += 1;
        }
        let i0 = rng.next_usize(r_steps);
        let i1 = rng.next_usize(r_steps);
        let a0 = add_mod(sa[i0], sa[i1], q);
        let b0 = add_mod(sb[i0], sb[i1], q);
        let v0 = mul_mod(sv[i0], sv[i1], p);
        mul_ops += 1;

        let (mut tx, mut ta, mut tb) = (v0, a0, b0);
        let (mut hx, mut ha, mut hb) = (v0, a0, b0);

        for _ in 0..max_steps {
            let ht = (tx as usize) % r_steps;
            tx = mul_mod(tx, sv[ht], p);
            ta = add_mod(ta, sa[ht], q);
            tb = add_mod(tb, sb[ht], q);
            mul_ops += 1;

            let hh1 = (hx as usize) % r_steps;
            hx = mul_mod(hx, sv[hh1], p);
            ha = add_mod(ha, sa[hh1], q);
            hb = add_mod(hb, sb[hh1], q);
            let hh2 = (hx as usize) % r_steps;
            hx = mul_mod(hx, sv[hh2], p);
            ha = add_mod(ha, sa[hh2], q);
            hb = add_mod(hb, sb[hh2], q);
            mul_ops += 2;

            if tx == hx {
                let db = sub_mod(hb, tb, q);
                if db == 0 {
                    break;
                }
                let da = sub_mod(ta, ha, q);
                if let Some(inv_db) = inv_mod(db, q) {
                    let k_rec = mul_mod(da, inv_db, q);
                    if pow_mod(grp.g, k_rec, p) == h {
                        return Some(FpMulRhoResult {
                            mul_ops,
                            recovered_k: k_rec,
                            verified: true,
                        });
                    }
                }
                break;
            }
        }
    }
    None
}
