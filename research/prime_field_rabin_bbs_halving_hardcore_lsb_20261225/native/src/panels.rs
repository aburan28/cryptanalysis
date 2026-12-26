use std::collections::BTreeMap;

use crate::arith::{
    add_mod, crt_pair, cubic_discriminant, gcd_u64, is_prime_u64, legendre_symbol, mul_mod,
    pow_mod, random_blum_modulus, sub_mod,
};
use crate::ec::{
    generate_full_2_torsion_curve, generate_prime_order_curve, pollard_rho_w16_neg, Curve, Point,
};
use crate::prng::{eval_binary_predictor, get_seed, ols_fit, OlsFit, SplitMix64};

// =============================================================================
// Panel 1: Live Rabin sqrt(y) mod M -> Factor M & BBS Trapdoor Reversal
// =============================================================================

#[derive(Clone, Debug)]
pub struct Panel1ModulusRow {
    pub index: usize,
    pub bits: u32,
    pub modulus: u64,
    pub p: u64,
    pub q: u64,
    pub rabin_trials: usize,
    pub rabin_factored: usize,
    pub rabin_mean_queries: f64,
    pub bbs_steps: usize,
    pub bbs_exact_steps: usize,
    pub bbs_full_reversal: bool,
}

#[derive(Clone, Debug)]
pub struct Panel1Output {
    pub rows: Vec<Panel1ModulusRow>,
    pub total_moduli: usize,
    pub moduli_factored: usize,
    pub total_rabin_trials: usize,
    pub rabin_trials_verified: usize,
    pub rabin_overall_mean_queries: f64,
    pub rabin_query_ols: OlsFit,
    pub total_bbs_moduli: usize,
    pub bbs_moduli_exact: usize,
    pub total_bbs_steps: usize,
    pub bbs_steps_exact: usize,
}

/// Blind Rabin square-root oracle: given y = x^2 mod M, returns one of the 4 square roots
/// chosen uniformly at random (independent of x).
pub fn rabin_blind_sqrt_oracle(y: u64, p: u64, q: u64, rng: &mut SplitMix64) -> u64 {
    let rp = pow_mod(y % p, (p + 1) / 4, p);
    let rq = pow_mod(y % q, (q + 1) / 4, q);
    let choice = rng.next_u64() & 3;
    let sp = if (choice & 1) == 0 { rp } else { (p - rp) % p };
    let sq = if (choice & 2) == 0 { rq } else { (q - rq) % q };
    crt_pair(sp, p, sq, q)
}

/// Unique principal square root in QR_M for Blum modulus M = p*q (p = q = 3 mod 4).
pub fn bbs_principal_sqrt(y: u64, p: u64, q: u64) -> u64 {
    let rp = pow_mod(y % p, (p + 1) / 4, p);
    let rq = pow_mod(y % q, (q + 1) / 4, q);
    crt_pair(rp, p, rq, q)
}

pub fn run_panel1(streams: &BTreeMap<String, u64>) -> Panel1Output {
    const BLUM_BITS: [u32; 24] = [
        24, 24, 24, 28, 28, 28, 32, 32, 32, 36, 36, 36, 40, 40, 40, 44, 44, 44, 48, 48, 48, 56,
        56, 56,
    ];
    const TRIALS_PER_MOD: usize = 16;
    const BBS_STEPS: usize = 10;

    let mut rng_mod = SplitMix64::new(get_seed(streams, "panel1_blum_moduli", 202612259711));
    let mut rng_rab = SplitMix64::new(get_seed(streams, "panel1_rabin_oracle", 202612259712));
    let mut rng_bbs = SplitMix64::new(get_seed(streams, "panel1_bbs_states", 202612259713));

    let mut rows = Vec::with_capacity(BLUM_BITS.len());
    let mut xs = Vec::with_capacity(BLUM_BITS.len());
    let mut ys = Vec::with_capacity(BLUM_BITS.len());
    let mut total_queries = 0usize;
    let mut total_trials = 0usize;
    let mut verified_trials = 0usize;
    let mut moduli_factored = 0usize;
    let mut bbs_moduli_exact = 0usize;
    let mut total_bbs_steps = 0usize;
    let mut bbs_steps_exact = 0usize;

    for (idx, &bits) in BLUM_BITS.iter().enumerate() {
        let (m, p, q) = random_blum_modulus(&mut rng_mod, bits);
        assert_eq!(p % 4, 3);
        assert_eq!(q % 4, 3);
        assert_eq!((p as u128) * (q as u128), m as u128);

        let mut mod_queries = 0usize;
        let mut mod_factored = 0usize;
        for _ in 0..TRIALS_PER_MOD {
            total_trials += 1;
            let mut q_cnt = 0usize;
            let mut factored = false;
            while q_cnt < 128 {
                q_cnt += 1;
                let mut x = rng_rab.gen_range_inclusive(2, m - 2);
                while gcd_u64(x, m) != 1 {
                    x = rng_rab.gen_range_inclusive(2, m - 2);
                }
                let y = mul_mod(x, x, m);
                let r = rabin_blind_sqrt_oracle(y, p, q, &mut rng_rab);
                debug_assert_eq!(mul_mod(r, r, m), y);
                let diff = x.abs_diff(r);
                let g = gcd_u64(diff, m);
                if g > 1 && g < m {
                    let other = m / g;
                    if g.checked_mul(other) == Some(m) && is_prime_u64(g) && is_prime_u64(other) {
                        factored = true;
                        break;
                    }
                }
            }
            if factored {
                mod_factored += 1;
                verified_trials += 1;
            }
            mod_queries += q_cnt;
        }
        if mod_factored == TRIALS_PER_MOD {
            moduli_factored += 1;
        }
        total_queries += mod_queries;
        let mean_q = mod_queries as f64 / TRIALS_PER_MOD as f64;
        xs.push((m as f64).log2());
        ys.push(mean_q.log2());

        // Live BBS trapdoor backwards state recovery
        let mut seed_s = rng_bbs.gen_range_inclusive(2, m - 2);
        while gcd_u64(seed_s, m) != 1 {
            seed_s = rng_bbs.gen_range_inclusive(2, m - 2);
        }
        let mut states = Vec::with_capacity(BBS_STEPS + 1);
        let mut cur = mul_mod(seed_s, seed_s, m); // guaranteed in QR_M
        states.push(cur);
        for _ in 0..BBS_STEPS {
            cur = mul_mod(cur, cur, m);
            states.push(cur);
        }
        let mut rev = *states.last().unwrap();
        let mut exact_cnt = 0usize;
        for step in (0..BBS_STEPS).rev() {
            rev = bbs_principal_sqrt(rev, p, q);
            if rev == states[step] {
                exact_cnt += 1;
            }
        }
        total_bbs_steps += BBS_STEPS;
        bbs_steps_exact += exact_cnt;
        let full_rev = exact_cnt == BBS_STEPS;
        if full_rev {
            bbs_moduli_exact += 1;
        }

        rows.push(Panel1ModulusRow {
            index: idx,
            bits,
            modulus: m,
            p,
            q,
            rabin_trials: TRIALS_PER_MOD,
            rabin_factored: mod_factored,
            rabin_mean_queries: mean_q,
            bbs_steps: BBS_STEPS,
            bbs_exact_steps: exact_cnt,
            bbs_full_reversal: full_rev,
        });
    }

    Panel1Output {
        rows,
        total_moduli: BLUM_BITS.len(),
        moduli_factored,
        total_rabin_trials: total_trials,
        rabin_trials_verified: verified_trials,
        rabin_overall_mean_queries: total_queries as f64 / total_trials as f64,
        rabin_query_ols: ols_fit(&xs, &ys),
        total_bbs_moduli: BLUM_BITS.len(),
        bbs_moduli_exact,
        total_bbs_steps,
        bbs_steps_exact,
    }
}

// =============================================================================
// Panel 2: Prime-Order Point Halving, N-Free Quartic Halving, & LSB(k)-Oracle Reduction
// =============================================================================

#[derive(Clone, Debug)]
pub struct Panel2CurveRow {
    pub index: usize,
    pub bits: u32,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub exact_halvings_ok: usize,
    pub exact_halvings_total: usize,
    pub quartic_unique_ok: usize,
    pub quartic_total: usize,
    pub exact_lsb_solved: usize,
    pub exact_lsb_mean_halvings: f64,
    pub exact_lsb_mean_ec_ops: f64,
    pub noisy_lsb_solved: usize,
    pub noisy_lsb_mean_halvings: f64,
    pub noisy_lsb_mean_queries: f64,
    pub noisy_lsb_mean_ec_ops: f64,
    pub rho_solved: usize,
    pub rho_mean_steps: f64,
    pub rho_mean_ec_ops: f64,
}

#[derive(Clone, Debug)]
pub struct Panel2Output {
    pub curve_rows: Vec<Panel2CurveRow>,
    pub total_curves: usize,
    pub exact_halvings_ok: usize,
    pub exact_halvings_total: usize,
    pub quartic_unique_ok: usize,
    pub quartic_total: usize,
    pub full2t_curves: usize,
    pub full2t_points_total: usize,
    pub full2t_deg4_exact: usize,
    pub exact_lsb_solved: usize,
    pub exact_lsb_total: usize,
    pub exact_lsb_halvings_ols: OlsFit,
    pub exact_lsb_ec_ops_ols: OlsFit,
    pub noisy_lsb_solved: usize,
    pub noisy_lsb_total: usize,
    pub noisy_lsb_halvings_ols: OlsFit,
    pub noisy_lsb_queries_ols: OlsFit,
    pub matched_rho_solved: usize,
    pub matched_rho_total: usize,
    pub matched_rho_steps_ols: OlsFit,
    pub matched_rho_ec_ops_ols: OlsFit,
    pub speedup_22b_steps_vs_rho: f64,
    pub speedup_22b_ec_ops_vs_rho: f64,
}

/// Stateless 80%-accurate noisy LSB oracle keyed deterministically on (curve_idx, point_x, point_y).
fn noisy_lsb_oracle_80(curve_idx: usize, pt: Point, true_k: u64, salt: u64) -> u8 {
    let (px, py) = match pt {
        Point::Inf => (0u64, 0u64),
        Point::Affine(x, y) => (x, y),
    };
    let mut h = (curve_idx as u64).wrapping_mul(0x9e37_79b9_7f4a_7c15) ^ salt;
    h ^= px.wrapping_mul(0xbf58_476d_1ce4_e5b9);
    h = (h ^ (h >> 30)).wrapping_mul(0x94d0_49bb_1331_11eb);
    h ^= py.wrapping_mul(0x2545_f491_4f6c_dd1d);
    h ^= h >> 27;
    let true_bit = (true_k & 1) as u8;
    if (h % 100) < 80 {
        true_bit
    } else {
        true_bit ^ 1
    }
}

/// Exact bit-by-bit halving reduction using an exact LSB(k) oracle.
/// Returns (recovered_k, halvings, ec_ops).
pub fn lsb_halving_reduction_exact(curve: &Curve, q: Point, k_true: u64) -> (u64, u64, u64) {
    let m = 64 - curve.order.leading_zeros();
    let mut cur_q = q;
    let mut cur_k = k_true;
    let mut k_rec = 0u64;
    let mut halvings = 0u64;
    let mut ec_ops = 0u64;

    for j in 0..m {
        let b = cur_k & 1;
        if b == 1 {
            k_rec |= 1u64 << j;
            cur_q = curve.sub(cur_q, curve.generator);
            ec_ops += 1;
            cur_k -= 1;
        }
        let (next_q, h_ops) = curve.halve_counted(cur_q);
        cur_q = next_q;
        cur_k >>= 1;
        halvings += 1;
        ec_ops += h_ops;
    }
    (k_rec, halvings, ec_ops)
}

/// Noisy 80% LSB(k) oracle halving reduction amplified by majority vote over T randomized even shifts
/// Q_j + [2*r_i]G (which preserve LSB(k_j) identically whenever k_j + 2*r_i < N).
pub fn lsb_halving_reduction_noisy80(
    curve: &Curve,
    curve_idx: usize,
    q: Point,
    k_true: u64,
    votes: usize,
    salt: u64,
    rng: &mut SplitMix64,
) -> (u64, u64, u64, u64) {
    let m = 64 - curve.order.leading_zeros();
    let n = curve.order;
    let mut total_halvings = 0u64;
    let mut total_queries = 0u64;
    let mut total_ec_ops = 0u64;

    // Precompute [2]G once for stepping even shifts Q_j + [2*r]G in O(1) EC ops per vote
    let two_g = curve.double(curve.generator);
    total_ec_ops += 1;

    // Attempt 0: standard majority vote on all bits; Attempt 1 (rare wraparound at j=0 if k_true > N - 2*votes):
    // flip b_0 and finish deterministically with zero wraparound for all j >= 1 (since k_j < N/2).
    for flip_b0 in [false, true] {
        let mut cur_q = q;
        let mut cur_k = k_true;
        let mut k_rec = 0u64;
        for j in 0..m {
            let b = if j == 0 && flip_b0 {
                // Flip the first bit decision only if attempt 0 missed due to j=0 wraparound
                let mut ones = 0usize;
                let mut shift_q = cur_q;
                let mut shift_k = cur_k;
                for _ in 0..votes {
                    let bit = noisy_lsb_oracle_80(curve_idx, shift_q, shift_k, salt);
                    ones += bit as usize;
                    total_queries += 1;
                    shift_q = curve.add(shift_q, two_g);
                    shift_k = add_mod(shift_k, 2, n);
                    total_ec_ops += 1;
                }
                let maj = u64::from(ones * 2 > votes);
                maj ^ 1
            } else {
                // Choose a small random even starting offset so shifts stay well inside [0, N/2) for j >= 1
                let max_r = if j == 0 {
                    1
                } else {
                    ((n / 4).saturating_sub(votes as u64)).max(1)
                };
                let r0 = rng.gen_range(max_r);
                let (off_pt, off_ops) = if r0 == 0 {
                    (Point::Inf, 0)
                } else {
                    curve.scalar_mul_counted(2 * r0, curve.generator)
                };
                total_ec_ops += off_ops;
                let mut shift_q = curve.add(cur_q, off_pt);
                if r0 > 0 {
                    total_ec_ops += 1;
                }
                let mut shift_k = add_mod(cur_k, 2 * r0, n);
                let mut ones = 0usize;
                for _ in 0..votes {
                    let bit = noisy_lsb_oracle_80(curve_idx, shift_q, shift_k, salt);
                    ones += bit as usize;
                    total_queries += 1;
                    shift_q = curve.add(shift_q, two_g);
                    shift_k = add_mod(shift_k, 2, n);
                    total_ec_ops += 1;
                }
                u64::from(ones * 2 > votes)
            };

            if b == 1 {
                k_rec |= 1u64 << j;
                cur_q = curve.sub(cur_q, curve.generator);
                total_ec_ops += 1;
                cur_k = sub_mod(cur_k, 1, n);
            }
            let (next_q, h_ops) = curve.halve_counted(cur_q);
            cur_q = next_q;
            cur_k = mul_mod(cur_k, n.div_ceil(2), n);
            total_halvings += 1;
            total_ec_ops += h_ops;
        }
        if curve.scalar_mul(k_rec, curve.generator) == q {
            return (k_rec, total_halvings, total_queries, total_ec_ops);
        }
    }
    (0, total_halvings, total_queries, total_ec_ops)
}

pub fn run_panel2(streams: &BTreeMap<String, u64>) -> Panel2Output {
    const CURVE_BITS: [u32; 24] = [
        12, 12, 12, 12, 14, 14, 14, 14, 16, 16, 16, 16, 18, 18, 18, 18, 20, 20, 20, 20, 22, 22,
        22, 22,
    ];
    const FULL2T_BITS: [u32; 8] = [12, 14, 16, 18, 20, 22, 16, 18];
    const EXACT_HALVE_PTS: usize = 1000;
    const QUARTIC_HALVE_PTS: usize = 100;
    const FULL2T_PTS: usize = 50;
    const LSB_TARGETS: usize = 4;
    const NOISY_VOTES: usize = 75;

    let mut rng_c = SplitMix64::new(get_seed(streams, "panel2_prime_curves", 202612259721));
    let mut rng_2t = SplitMix64::new(get_seed(streams, "panel2_full2t_curves", 202612259722));
    let mut rng_hp = SplitMix64::new(get_seed(streams, "panel2_halving_points", 202612259723));
    let mut rng_lt = SplitMix64::new(get_seed(streams, "panel2_lsb_targets", 202612259724));
    let mut rng_no = SplitMix64::new(get_seed(streams, "panel2_noisy_oracle", 202612259725));
    let mut rng_rh = SplitMix64::new(get_seed(streams, "panel2_rho_matched", 202612259726));

    let mut curve_rows = Vec::with_capacity(CURVE_BITS.len());
    let mut exact_halvings_ok = 0usize;
    let mut exact_halvings_total = 0usize;
    let mut quartic_unique_ok = 0usize;
    let mut quartic_total = 0usize;
    let mut exact_lsb_solved = 0usize;
    let mut noisy_lsb_solved = 0usize;
    let mut matched_rho_solved = 0usize;

    let mut xs_bits = Vec::new();
    let mut ys_exact_halv = Vec::new();
    let mut ys_exact_ops = Vec::new();
    let mut ys_noisy_halv = Vec::new();
    let mut ys_noisy_q = Vec::new();
    let mut ys_rho_steps = Vec::new();
    let mut ys_rho_ops = Vec::new();

    let mut sum_22b_exact_halv = 0.0;
    let mut sum_22b_exact_ops = 0.0;
    let mut sum_22b_rho_steps = 0.0;
    let mut sum_22b_rho_ops = 0.0;
    let mut cnt_22b = 0usize;

    for (idx, &bits) in CURVE_BITS.iter().enumerate() {
        let curve = generate_prime_order_curve(&mut rng_c, bits);

        // Panel 2A: Exact scalar halving on 1,000 points + N-free quartic halving on 100 points
        let mut c_exact_ok = 0usize;
        let mut c_quartic_ok = 0usize;
        for pt_idx in 0..EXACT_HALVE_PTS {
            let k = rng_hp.gen_range_inclusive(1, curve.order - 1);
            let q = curve.scalar_mul(k, curve.generator);
            let h = curve.halve(q);
            if curve.double(h) == q {
                c_exact_ok += 1;
            }
            if pt_idx < QUARTIC_HALVE_PTS {
                let qr = curve.quartic_halve_n_free(q, &mut rng_hp);
                if qr.rational_deg == 1 && qr.roots.len() == 1 && qr.half_point == Some(h) {
                    c_quartic_ok += 1;
                }
            }
        }
        exact_halvings_ok += c_exact_ok;
        exact_halvings_total += EXACT_HALVE_PTS;
        quartic_unique_ok += c_quartic_ok;
        quartic_total += QUARTIC_HALVE_PTS;

        // Panel 2B: Exact & Noisy 80% LSB(k)-oracle halving reduction + matched W=16 Pollard rho
        let mut c_ex_ok = 0usize;
        let mut c_ex_halv = 0u64;
        let mut c_ex_ops = 0u64;
        let mut c_no_ok = 0usize;
        let mut c_no_halv = 0u64;
        let mut c_no_q = 0u64;
        let mut c_no_ops = 0u64;
        let mut c_rho_ok = 0usize;
        let mut c_rho_steps = 0u64;
        let mut c_rho_ops = 0u64;

        for t_idx in 0..LSB_TARGETS {
            let k_true = rng_lt.gen_range_inclusive(1, curve.order - 1);
            let q = curve.scalar_mul(k_true, curve.generator);

            let (k_ex, h_ex, ops_ex) = lsb_halving_reduction_exact(&curve, q, k_true);
            if k_ex == k_true && curve.scalar_mul(k_ex, curve.generator) == q {
                c_ex_ok += 1;
            }
            c_ex_halv += h_ex;
            c_ex_ops += ops_ex;

            let salt = 0x517c_c1b7_2722_0a95u64 ^ ((t_idx as u64) << 16) ^ (idx as u64);
            let (k_no, h_no, q_no, ops_no) = lsb_halving_reduction_noisy80(
                &curve,
                idx,
                q,
                k_true,
                NOISY_VOTES,
                salt,
                &mut rng_no,
            );
            if k_no == k_true && curve.scalar_mul(k_no, curve.generator) == q {
                c_no_ok += 1;
            }
            c_no_halv += h_no;
            c_no_q += q_no;
            c_no_ops += ops_no;

            if let Some((k_rho, r_ops, r_steps)) = pollard_rho_w16_neg(&curve, q, &mut rng_rh) {
                if k_rho == k_true && curve.scalar_mul(k_rho, curve.generator) == q {
                    c_rho_ok += 1;
                }
                c_rho_ops += r_ops;
                c_rho_steps += r_steps;
            }
        }

        exact_lsb_solved += c_ex_ok;
        noisy_lsb_solved += c_no_ok;
        matched_rho_solved += c_rho_ok;

        let tf = LSB_TARGETS as f64;
        let m_ex_halv = c_ex_halv as f64 / tf;
        let m_ex_ops = c_ex_ops as f64 / tf;
        let m_no_halv = c_no_halv as f64 / tf;
        let m_no_q = c_no_q as f64 / tf;
        let m_no_ops = c_no_ops as f64 / tf;
        let m_rho_steps = c_rho_steps as f64 / tf;
        let m_rho_ops = c_rho_ops as f64 / tf;

        let log_n = (curve.order as f64).log2();
        xs_bits.push(log_n);
        ys_exact_halv.push(m_ex_halv.log2());
        ys_exact_ops.push(m_ex_ops.log2());
        ys_noisy_halv.push(m_no_halv.log2());
        ys_noisy_q.push(m_no_q.log2());
        ys_rho_steps.push(m_rho_steps.max(1.0).log2());
        ys_rho_ops.push(m_rho_ops.max(1.0).log2());

        if bits == 22 {
            sum_22b_exact_halv += m_ex_halv;
            sum_22b_exact_ops += m_ex_ops;
            sum_22b_rho_steps += m_rho_steps;
            sum_22b_rho_ops += m_rho_ops;
            cnt_22b += 1;
        }

        curve_rows.push(Panel2CurveRow {
            index: idx,
            bits,
            p: curve.p,
            a: curve.a,
            b: curve.b,
            order: curve.order,
            exact_halvings_ok: c_exact_ok,
            exact_halvings_total: EXACT_HALVE_PTS,
            quartic_unique_ok: c_quartic_ok,
            quartic_total: QUARTIC_HALVE_PTS,
            exact_lsb_solved: c_ex_ok,
            exact_lsb_mean_halvings: m_ex_halv,
            exact_lsb_mean_ec_ops: m_ex_ops,
            noisy_lsb_solved: c_no_ok,
            noisy_lsb_mean_halvings: m_no_halv,
            noisy_lsb_mean_queries: m_no_q,
            noisy_lsb_mean_ec_ops: m_no_ops,
            rho_solved: c_rho_ok,
            rho_mean_steps: m_rho_steps,
            rho_mean_ec_ops: m_rho_ops,
        });
    }

    // Full-2-torsion control curves: verify deg(gcd(f_Q, x^p - x)) == 4 for Q = [2]P
    let mut full2t_deg4 = 0usize;
    let mut full2t_total = 0usize;
    for &bits in &FULL2T_BITS {
        let curve = generate_full_2_torsion_curve(&mut rng_2t, bits);
        let mut tested = 0usize;
        while tested < FULL2T_PTS {
            let p_pt = curve.random_point(&mut rng_2t);
            let q = curve.double(p_pt);
            // Require Q != Inf and Q not a 2-torsion point (y(Q) != 0) so all 4 halves have distinct x
            if let Point::Affine(_, yq) = q {
                if yq == 0 {
                    continue;
                }
                let qr = curve.quartic_halve_n_free(q, &mut rng_2t);
                if qr.rational_deg == 4 {
                    full2t_deg4 += 1;
                }
                tested += 1;
                full2t_total += 1;
            }
        }
    }

    let speedup_22b_steps = if cnt_22b > 0 {
        sum_22b_rho_steps / sum_22b_exact_halv
    } else {
        0.0
    };
    let speedup_22b_ec_ops = if cnt_22b > 0 {
        sum_22b_rho_ops / sum_22b_exact_ops
    } else {
        0.0
    };

    Panel2Output {
        curve_rows,
        total_curves: CURVE_BITS.len(),
        exact_halvings_ok,
        exact_halvings_total,
        quartic_unique_ok,
        quartic_total,
        full2t_curves: FULL2T_BITS.len(),
        full2t_points_total: full2t_total,
        full2t_deg4_exact: full2t_deg4,
        exact_lsb_solved,
        exact_lsb_total: CURVE_BITS.len() * LSB_TARGETS,
        exact_lsb_halvings_ols: ols_fit(&xs_bits, &ys_exact_halv),
        exact_lsb_ec_ops_ols: ols_fit(&xs_bits, &ys_exact_ops),
        noisy_lsb_solved,
        noisy_lsb_total: CURVE_BITS.len() * LSB_TARGETS,
        noisy_lsb_halvings_ols: ols_fit(&xs_bits, &ys_noisy_halv),
        noisy_lsb_queries_ols: ols_fit(&xs_bits, &ys_noisy_q),
        matched_rho_solved,
        matched_rho_total: CURVE_BITS.len() * LSB_TARGETS,
        matched_rho_steps_ols: ols_fit(&xs_bits, &ys_rho_steps),
        matched_rho_ec_ops_ols: ols_fit(&xs_bits, &ys_rho_ops),
        speedup_22b_steps_vs_rho: speedup_22b_steps,
        speedup_22b_ec_ops_vs_rho: speedup_22b_ec_ops,
    }
}

// =============================================================================
// Panel 3: Cold Prime-Field E(F_p) Hardcore-Bit & Halving-Orbit Wall
// Panel 4: Live Benchmarks on the 28 Cold Curves (12b..18b)
// =============================================================================

#[derive(Clone, Debug)]
pub struct PredictorSummary {
    pub name: String,
    pub total_targets: usize,
    pub accuracy: f64,
    pub auc: f64,
    pub mean_mi_bc_bits: f64,
    pub max_abs_z: f64,
    pub leaking_curves_z4: usize,
}

#[derive(Clone, Debug)]
pub struct Panel3CurveRow {
    pub index: usize,
    pub bits: u32,
    pub p: u64,
    pub order: u64,
    pub orbit_checks_ok: usize,
    pub orbit_checks_total: usize,
    pub quartic_deg1_ok: usize,
    pub quartic_root_match_ok: usize,
    pub cubic_disc_qr_ok: usize,
    pub x_parity_auc: f64,
    pub y_parity_auc: f64,
    pub x_legendre_auc: f64,
    pub half_x_parity_auc: f64,
    pub disc_parity_auc: f64,
    pub plugin_coord_solved: usize,
    pub plugin_disc_solved: usize,
    pub rho_solved: usize,
    pub rho_mean_steps: f64,
    pub rho_mean_ec_ops: f64,
}

#[derive(Clone, Debug)]
pub struct Panel3And4Output {
    pub curve_rows: Vec<Panel3CurveRow>,
    pub total_curves: usize,
    pub total_targets: usize,
    pub orbit_checks_ok: usize,
    pub orbit_checks_total: usize,
    pub quartic_deg1_ok: usize,
    pub quartic_root_match_ok: usize,
    pub cubic_disc_qr_ok: usize,
    pub predictors: Vec<PredictorSummary>,
    pub total_leaking_curves_any: usize,
    pub plugin_targets_total: usize,
    pub plugin_coord_solved_targets: usize,
    pub plugin_coord_solved_curves: usize,
    pub plugin_disc_solved_targets: usize,
    pub plugin_disc_solved_curves: usize,
    pub cold_rho_solved: usize,
    pub cold_rho_total: usize,
    pub cold_rho_steps_ols: OlsFit,
    pub cold_rho_ec_ops_ols: OlsFit,
    pub cold_rho_ram_bytes: usize,
}

#[derive(Clone, Copy)]
enum ColdPredictor {
    XParity,
    YParity,
    XLegendre,
    HalfXParity,
    QuarticDiscParity,
}

fn eval_cold_predictor(
    pred: ColdPredictor,
    curve: &Curve,
    q: Point,
    rng: &mut SplitMix64,
) -> u8 {
    match pred {
        ColdPredictor::XParity => match q {
            Point::Inf => 0,
            Point::Affine(x, _) => (x & 1) as u8,
        },
        ColdPredictor::YParity => match q {
            Point::Inf => 0,
            Point::Affine(_, y) => (y & 1) as u8,
        },
        ColdPredictor::XLegendre => match q {
            Point::Inf => 0,
            Point::Affine(x, _) => u8::from(legendre_symbol(x, curve.p) == 1),
        },
        ColdPredictor::HalfXParity => match curve.halve(q) {
            Point::Inf => 0,
            Point::Affine(xh, _) => (xh & 1) as u8,
        },
        ColdPredictor::QuarticDiscParity => {
            if let Some((c0, c1, c2)) = curve.quartic_halve_n_free(q, rng).cubic_cofactor {
                (cubic_discriminant(c0, c1, c2, curve.p) & 1) as u8
            } else {
                0
            }
        }
    }
}

/// Run the exact Panel 2B halving reduction using a cold coordinate/discriminant predictor.
fn cold_plugin_halving_attempt(
    curve: &Curve,
    q: Point,
    pred: ColdPredictor,
    votes: usize,
    rng: &mut SplitMix64,
) -> bool {
    let m = 64 - curve.order.leading_zeros();
    let two_g = curve.double(curve.generator);
    let mut cur_q = q;
    let mut k_rec = 0u64;
    for j in 0..m {
        let b = if votes <= 1 {
            eval_cold_predictor(pred, curve, cur_q, rng) as u64
        } else {
            let mut shift_q = cur_q;
            let mut ones = 0usize;
            for _ in 0..votes {
                ones += eval_cold_predictor(pred, curve, shift_q, rng) as usize;
                shift_q = curve.add(shift_q, two_g);
            }
            u64::from(ones * 2 > votes)
        };
        if b == 1 {
            k_rec |= 1u64 << j;
            cur_q = curve.sub(cur_q, curve.generator);
        }
        cur_q = curve.halve(cur_q);
    }
    k_rec > 0 && k_rec < curve.order && curve.scalar_mul(k_rec, curve.generator) == q
}

pub fn run_panel3_and_4(streams: &BTreeMap<String, u64>) -> Panel3And4Output {
    const COLD_BITS: [u32; 28] = [
        12, 12, 12, 12, 13, 13, 13, 13, 14, 14, 14, 14, 15, 15, 15, 15, 16, 16, 16, 16, 17, 17,
        17, 17, 18, 18, 18, 18,
    ];
    const TARGETS_PER_CURVE: usize = 1000;
    const ORBIT_DEPTH: usize = 8;
    const PLUGIN_TARGETS: usize = 4;
    const PLUGIN_VOTES: usize = 15;
    const RHO_TARGETS: usize = 4;

    let mut rng_c = SplitMix64::new(get_seed(streams, "panel3_cold_curves", 202612259731));
    let mut rng_t = SplitMix64::new(get_seed(streams, "panel3_cold_targets", 202612259732));
    let mut rng_p = SplitMix64::new(get_seed(streams, "panel3_plugin_targets", 202612259733));
    let mut rng_r = SplitMix64::new(get_seed(streams, "panel4_cold_rho", 202612259741));

    let pred_names = [
        "x_parity",
        "y_parity",
        "x_legendre",
        "half_x_parity",
        "quartic_disc_parity",
    ];
    let mut global_preds: [Vec<u8>; 5] = Default::default();
    let mut global_labels: Vec<u8> = Vec::with_capacity(COLD_BITS.len() * TARGETS_PER_CURVE);
    let mut sum_mi_bc = [0.0f64; 5];
    let mut max_abs_z = [0.0f64; 5];
    let mut leaking_curves = [0usize; 5];
    let mut total_leaking_curves_any = 0usize;

    let mut curve_rows = Vec::with_capacity(COLD_BITS.len());
    let mut orbit_checks_ok = 0usize;
    let mut orbit_checks_total = 0usize;
    let mut quartic_deg1_ok = 0usize;
    let mut quartic_root_match_ok = 0usize;
    let mut cubic_disc_qr_ok = 0usize;

    let mut plugin_coord_solved_targets = 0usize;
    let mut plugin_coord_solved_curves = 0usize;
    let mut plugin_disc_solved_targets = 0usize;
    let mut plugin_disc_solved_curves = 0usize;

    let mut cold_rho_solved = 0usize;
    let mut xs_rho = Vec::with_capacity(COLD_BITS.len());
    let mut ys_rho_steps = Vec::with_capacity(COLD_BITS.len());
    let mut ys_rho_ops = Vec::with_capacity(COLD_BITS.len());

    for (idx, &bits) in COLD_BITS.iter().enumerate() {
        let curve = generate_prime_order_curve(&mut rng_c, bits);

        let mut c_orbit_ok = 0usize;
        let mut c_deg1_ok = 0usize;
        let mut c_root_ok = 0usize;
        let mut c_qr_ok = 0usize;
        let mut c_preds: [Vec<u8>; 5] = [
            Vec::with_capacity(TARGETS_PER_CURVE),
            Vec::with_capacity(TARGETS_PER_CURVE),
            Vec::with_capacity(TARGETS_PER_CURVE),
            Vec::with_capacity(TARGETS_PER_CURVE),
            Vec::with_capacity(TARGETS_PER_CURVE),
        ];
        let mut c_labels = Vec::with_capacity(TARGETS_PER_CURVE);

        for _ in 0..TARGETS_PER_CURVE {
            let k = rng_t.gen_range_inclusive(1, curve.order - 1);
            let q = curve.scalar_mul(k, curve.generator);
            let lsb = (k & 1) as u8;
            c_labels.push(lsb);
            global_labels.push(lsb);

            // Panel 3A: 8-step halving orbit Q_j = [(N+1)/2]^j Q and exact [2^j]Q_j == Q
            let mut cur_q = q;
            let mut q1 = Point::Inf;
            for j in 0..ORBIT_DEPTH {
                if j == 1 {
                    q1 = cur_q;
                }
                // Check [2^j] cur_q == q by j doublings
                let mut dbl = cur_q;
                for _ in 0..j {
                    dbl = curve.double(dbl);
                }
                if dbl == q {
                    c_orbit_ok += 1;
                }
                cur_q = curve.halve(cur_q);
            }

            // Coordinate predictors
            let (xq, yq) = match q {
                Point::Affine(x, y) => (x, y),
                Point::Inf => (0, 0),
            };
            let x_half = match q1 {
                Point::Affine(xh, _) => xh,
                Point::Inf => 0,
            };
            let p0 = (xq & 1) as u8;
            let p1 = (yq & 1) as u8;
            let p2 = u8::from(legendre_symbol(xq, curve.p) == 1);
            let p3 = (x_half & 1) as u8;

            // Panel 3B: Quartic halving unique-root rigidity & cubic cofactor discriminant
            let qr = curve.quartic_halve_n_free(q, &mut rng_t);
            if qr.rational_deg == 1 {
                c_deg1_ok += 1;
                if qr.roots.len() == 1 && qr.roots[0] == x_half {
                    c_root_ok += 1;
                }
            }
            let p4 = if let Some((c0, c1, c2)) = qr.cubic_cofactor {
                let disc = cubic_discriminant(c0, c1, c2, curve.p);
                if legendre_symbol(disc, curve.p) == 1 {
                    c_qr_ok += 1;
                }
                (disc & 1) as u8
            } else {
                0
            };

            let vals = [p0, p1, p2, p3, p4];
            for s in 0..5 {
                c_preds[s].push(vals[s]);
                global_preds[s].push(vals[s]);
            }
        }

        orbit_checks_ok += c_orbit_ok;
        orbit_checks_total += TARGETS_PER_CURVE * ORBIT_DEPTH;
        quartic_deg1_ok += c_deg1_ok;
        quartic_root_match_ok += c_root_ok;
        cubic_disc_qr_ok += c_qr_ok;

        let mut c_aucs = [0.5f64; 5];
        let mut any_leak = false;
        for s in 0..5 {
            let st = eval_binary_predictor(&c_preds[s], &c_labels);
            c_aucs[s] = st.auc;
            sum_mi_bc[s] += st.mi_bc_bits;
            let az = st.z_score.abs();
            if az > max_abs_z[s] {
                max_abs_z[s] = az;
            }
            if az > 4.0 {
                leaking_curves[s] += 1;
                any_leak = true;
            }
        }
        if any_leak {
            total_leaking_curves_any += 1;
        }

        // Panel 3C: Cold plug-in halving reduction failure (4 full-bit targets/curve)
        let mut c_coord_solved = 0usize;
        let mut c_disc_solved = 0usize;
        let lo_full = curve.order / 2;
        for _ in 0..PLUGIN_TARGETS {
            let k = rng_p.gen_range_inclusive(lo_full.max(1), curve.order - 1);
            let q = curve.scalar_mul(k, curve.generator);
            let coord_ok = [
                ColdPredictor::XParity,
                ColdPredictor::YParity,
                ColdPredictor::XLegendre,
                ColdPredictor::HalfXParity,
            ]
            .iter()
            .any(|&pr| {
                cold_plugin_halving_attempt(&curve, q, pr, 1, &mut rng_p)
                    || cold_plugin_halving_attempt(&curve, q, pr, PLUGIN_VOTES, &mut rng_p)
            });
            if coord_ok {
                c_coord_solved += 1;
            }
            let disc_ok =
                cold_plugin_halving_attempt(&curve, q, ColdPredictor::QuarticDiscParity, 1, &mut rng_p)
                    || cold_plugin_halving_attempt(
                        &curve,
                        q,
                        ColdPredictor::QuarticDiscParity,
                        PLUGIN_VOTES,
                        &mut rng_p,
                    );
            if disc_ok {
                c_disc_solved += 1;
            }
        }
        plugin_coord_solved_targets += c_coord_solved;
        if c_coord_solved > 0 {
            plugin_coord_solved_curves += 1;
        }
        plugin_disc_solved_targets += c_disc_solved;
        if c_disc_solved > 0 {
            plugin_disc_solved_curves += 1;
        }

        // Panel 4: Live O(1)-RAM W=16 Pollard rho on the exact same 28 cold curves (4 targets/curve = 112)
        let mut c_rho_ok = 0usize;
        let mut c_rho_steps = 0u64;
        let mut c_rho_ops = 0u64;
        for _ in 0..RHO_TARGETS {
            let k = rng_r.gen_range_inclusive(1, curve.order - 1);
            let q = curve.scalar_mul(k, curve.generator);
            if let Some((k_rec, r_ops, r_steps)) = pollard_rho_w16_neg(&curve, q, &mut rng_r) {
                if k_rec == k && curve.scalar_mul(k_rec, curve.generator) == q {
                    c_rho_ok += 1;
                }
                c_rho_ops += r_ops;
                c_rho_steps += r_steps;
            }
        }
        cold_rho_solved += c_rho_ok;
        let m_steps = c_rho_steps as f64 / RHO_TARGETS as f64;
        let m_ops = c_rho_ops as f64 / RHO_TARGETS as f64;
        xs_rho.push((curve.order as f64).log2());
        ys_rho_steps.push(m_steps.max(1.0).log2());
        ys_rho_ops.push(m_ops.max(1.0).log2());

        curve_rows.push(Panel3CurveRow {
            index: idx,
            bits,
            p: curve.p,
            order: curve.order,
            orbit_checks_ok: c_orbit_ok,
            orbit_checks_total: TARGETS_PER_CURVE * ORBIT_DEPTH,
            quartic_deg1_ok: c_deg1_ok,
            quartic_root_match_ok: c_root_ok,
            cubic_disc_qr_ok: c_qr_ok,
            x_parity_auc: c_aucs[0],
            y_parity_auc: c_aucs[1],
            x_legendre_auc: c_aucs[2],
            half_x_parity_auc: c_aucs[3],
            disc_parity_auc: c_aucs[4],
            plugin_coord_solved: c_coord_solved,
            plugin_disc_solved: c_disc_solved,
            rho_solved: c_rho_ok,
            rho_mean_steps: m_steps,
            rho_mean_ec_ops: m_ops,
        });
    }

    let mut predictors = Vec::with_capacity(5);
    for s in 0..5 {
        let g = eval_binary_predictor(&global_preds[s], &global_labels);
        predictors.push(PredictorSummary {
            name: pred_names[s].to_string(),
            total_targets: g.total,
            accuracy: g.accuracy,
            auc: g.auc,
            mean_mi_bc_bits: sum_mi_bc[s] / COLD_BITS.len() as f64,
            max_abs_z: max_abs_z[s],
            leaking_curves_z4: leaking_curves[s],
        });
    }

    // O(1) RAM footprint for W=16 Floyd Pollard rho: 16 step points (24B) + 16 u/v pairs (16B) + tortoise & hare (64B)
    let cold_rho_ram_bytes = 16 * (24 + 16) + 64;

    Panel3And4Output {
        curve_rows,
        total_curves: COLD_BITS.len(),
        total_targets: COLD_BITS.len() * TARGETS_PER_CURVE,
        orbit_checks_ok,
        orbit_checks_total,
        quartic_deg1_ok,
        quartic_root_match_ok,
        cubic_disc_qr_ok,
        predictors,
        total_leaking_curves_any,
        plugin_targets_total: COLD_BITS.len() * PLUGIN_TARGETS,
        plugin_coord_solved_targets,
        plugin_coord_solved_curves,
        plugin_disc_solved_targets,
        plugin_disc_solved_curves,
        cold_rho_solved,
        cold_rho_total: COLD_BITS.len() * RHO_TARGETS,
        cold_rho_steps_ols: ols_fit(&xs_rho, &ys_rho_steps),
        cold_rho_ec_ops_ols: ols_fit(&xs_rho, &ys_rho_ops),
        cold_rho_ram_bytes,
    }
}
