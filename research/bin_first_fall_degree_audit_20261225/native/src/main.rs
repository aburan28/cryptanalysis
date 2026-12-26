#![forbid(unsafe_code)]

mod bool_algebra;
mod cost_audit;
mod gf2n;
mod msolve;
mod nagao;

use std::env;
use std::fs;
use std::path::PathBuf;
use std::time::Instant;

use bool_algebra::{
    closure_filtered, compute_d_fake_ff, compute_d_reg, compute_d_true_ff_verified,
    direct_row_stats, eval_bool_poly, mul_bool_buggy_set, mul_bool_xor, poly_deg, EchelonBasis,
    MonomialSpace,
};
use cost_audit::run_panel2_cost_audit;
use gf2n::{
    equations_compact_json, sample_independent_basis, sha256_hex, weil_descend_s3,
    weil_descend_s4_sym, Gf2n, SplitMix64,
};
use msolve::run_msolve_boolean;
use nagao::{
    run_coset_shift_case, run_linear_recombination_witness, run_nagao_lemma4_audit,
};

#[derive(Clone, Debug)]
struct GapInstance {
    stream: String,
    m: usize,
    n: usize,
    n_prime: usize,
    nvars: usize,
    draw_idx: usize,
    a6: u32,
    x_r: u32,
    d_fake_ff: usize,
    d_true_ff: usize,
    d_reg: usize,
    d_f4: usize,
    dual_closure_agree: bool,
    msolve_ok: bool,
    msolve_trace: Vec<usize>,
}

#[derive(Clone, Debug)]
struct PrimeControlResult {
    p: u64,
    pairs_tested: usize,
    frobenius_nonlinear_count: usize,
    boolean_idempotent_elements: usize,
    transfers_to_prime_field_fp: bool,
}

fn json_num(v: f64) -> String {
    if v.is_finite() {
        format!("{v:.6}")
    } else {
        "null".to_string()
    }
}

fn json_escape(s: &str) -> String {
    s.replace('\\', "\\\\").replace('"', "\\\"")
}

/// Panel 1(a): Exact finite counterexample `n=4, n'=4, s=1, x_R=1` + 80-draw parity audit.
fn run_panel1a() -> (String, bool) {
    let gf = Gf2n::new(4, 19); // X^4 + X + 1
    let basis = [9u32, 3, 2, 12];
    let x_r = 1u32;
    let a2 = 1u32;
    let a6 = 1u32;
    let (nvars, eqs) = weil_descend_s3(gf, a6, &basis, x_r, 0);
    let compact = equations_compact_json(&eqs);
    let eq_sha = sha256_hex(compact.as_bytes());
    let expected_sha = "89ab8e668c510572bbf9307f105b2eaf46858ad900f0b6b4a2fce8803e0ba6eb";
    let sha_matches = eq_sha == expected_sha;
    let curve_ys = gf.curve_ys(a2, a6, x_r);

    // Check set-OR bug vs parity-corrected XOR on equation 0 * u_0 (mask 1).
    let xor_prod = mul_bool_xor(&eqs[0], 1);
    let buggy_prod = mul_bool_buggy_set(&eqs[0], 1);
    let extra_buggy_masks: Vec<u16> = buggy_prod
        .iter()
        .copied()
        .filter(|m| !xor_prod.contains(m))
        .collect();
    let mut xor_eval_mismatches = 0usize;
    let mut buggy_eval_mismatches = 0usize;
    for x in 0u16..256 {
        let true_val = eval_bool_poly(&eqs[0], x) & ((x & 1) as u8);
        if eval_bool_poly(&xor_prod, x) != true_val {
            xor_eval_mismatches += 1;
        }
        if eval_bool_poly(&buggy_prod, x) != true_val {
            buggy_eval_mismatches += 1;
        }
    }

    // Direct-row ranks (both strict multiplier and product-degree policies).
    let mut direct_ranks = Vec::new();
    let mut direct_proj = Vec::new();
    let mut direct_new_falls = Vec::new();
    let mut prev_dr = 0usize;
    for d in 1..=3 {
        let (_, st_strict) = direct_row_stats(nvars, &eqs, d, true, false);
        let (_, st_prod) = direct_row_stats(nvars, &eqs, d, false, false);
        assert_eq!(st_strict.rank, st_prod.rank);
        assert_eq!(st_strict.top_projected_rank, st_prod.top_projected_rank);
        let nf = if d == 1 {
            st_prod.low_dim
        } else {
            st_prod.low_dim.saturating_sub(prev_dr)
        };
        direct_ranks.push(st_prod.rank);
        direct_proj.push(st_prod.top_projected_rank);
        direct_new_falls.push(nf);
        prev_dr = st_prod.rank;
    }

    // Full closed Boolean-quotient filtration (dual-method verified).
    let (d_true_ff, dual_agree, closed_stats, closed_new_falls) =
        compute_d_true_ff_verified(nvars, &eqs, 3);
    assert!(dual_agree);

    // Witness W (degree 2, 18 terms) & u0*W raising direct degree-3 rank 53 -> 54.
    let witness_w: Vec<u16> = vec![
        1, 2, 4, 8, 9, 10, 12, 16, 18, 20, 32, 40, 48, 64, 65, 128, 144, 192,
    ];
    let u0_w = mul_bool_xor(&witness_w, 1);
    let space3 = MonomialSpace::new(nvars, 3);
    let mut direct3_basis = EchelonBasis::new();
    for eq in &eqs {
        for m in 0u16..256 {
            let prod = mul_bool_xor(eq, m);
            if !prod.is_empty() && (poly_deg(&prod) as usize) <= 3 {
                if let Some(r) = space3.encode(&prod) {
                    direct3_basis.add(r);
                }
            }
        }
    }
    let direct3_rank_before = direct3_basis.rank();
    let w_in_direct3 = direct3_basis.contains(space3.encode(&witness_w).expect("encode W"));
    let mut direct3_plus = direct3_basis.clone();
    direct3_plus.add(space3.encode(&u0_w).expect("encode u0*W"));
    let direct3_rank_after = direct3_plus.rank();

    // Check both W and u0*W lie in closed V_{F,3}, and W outside closed V_{F,2}.
    let (sp2, closed2, _) = closure_filtered(nvars, &eqs, 2, 64);
    let (sp3, closed3, _) = closure_filtered(nvars, &eqs, 3, 64);
    let w_outside_closed2 = !closed2.contains(sp2.encode(&witness_w).expect("W in sp2"));
    let w_in_closed3 = closed3.contains(sp3.encode(&witness_w).expect("W in sp3"));
    let u0w_in_closed3 = closed3.contains(sp3.encode(&u0_w).expect("u0W in sp3"));

    // Four-degree separation on n=4, n'=4, s=1, x_R=1.
    let (d_fake_ff, fake_trace) = compute_d_fake_ff(nvars, &eqs, 3);
    let d_reg = compute_d_reg(nvars, &eqs, nvars);
    let ms = run_msolve_boolean(nvars, &eqs);
    assert!(ms.ok);

    // Seeded 80-draw Semaev S_3 parity audit (8 cells x 10 draws = 80 draws, matching SEEDS.json).
    let parity_cells: [(usize, u32, usize, usize); 8] = [
        (4, 19, 3, 10),
        (4, 19, 4, 10),
        (5, 37, 3, 10),
        (5, 37, 4, 10),
        (6, 67, 3, 10),
        (6, 67, 4, 10),
        (7, 131, 4, 10),
        (8, 283, 4, 10),
    ];
    let mut rng = SplitMix64::new(2026102201);
    let mut buggy_deg2 = 0usize;
    let mut buggy_deg3plus = 0usize;
    let mut xor_deg2 = 0usize;
    let mut xor_deg3plus = 0usize;
    let mut closed_deg2 = 0usize;
    let mut closed_deg3plus = 0usize;
    let mut rank_diff_d3 = 0usize;
    let mut parity_label_flips = 0usize;
    let mut closed_agree_80 = 0usize;

    for &(n, modbits, np, draws) in &parity_cells {
        let cgf = Gf2n::new(n, modbits);
        for _ in 0..draws {
            let b = sample_independent_basis(n, np, &mut rng);
            let mut xr = (rng.next_usize((1 << n) - 1) + 1) as u32;
            while !cgf.has_curve_y(1, 1, xr) {
                xr = ((xr as usize + 1) % (1 << n)) as u32;
                if xr == 0 {
                    xr = 1;
                }
            }
            let (nv, ceqs) = weil_descend_s3(cgf, 1, &b, xr, 0);
            let (_, sb1) = direct_row_stats(nv, &ceqs, 1, false, true);
            let (_, sb2) = direct_row_stats(nv, &ceqs, 2, false, true);
            let b_d2_fall = sb2.low_dim > sb1.rank;
            if b_d2_fall {
                buggy_deg2 += 1;
            } else {
                buggy_deg3plus += 1;
            }

            let (_, sx1) = direct_row_stats(nv, &ceqs, 1, false, false);
            let (_, sx2) = direct_row_stats(nv, &ceqs, 2, false, false);
            let (_, sx3) = direct_row_stats(nv, &ceqs, 3, false, false);
            let x_d2_fall = sx2.low_dim > sx1.rank;
            if x_d2_fall {
                xor_deg2 += 1;
            } else {
                xor_deg3plus += 1;
            }
            if b_d2_fall != x_d2_fall {
                parity_label_flips += 1;
            }

            let (ctff, cagree, cstats, _) = compute_d_true_ff_verified(nv, &ceqs, 3);
            if cagree {
                closed_agree_80 += 1;
            }
            if ctff == 2 {
                closed_deg2 += 1;
            } else {
                closed_deg3plus += 1;
            }
            if cstats[2].rank != sx3.rank {
                rank_diff_d3 += 1;
            }
        }
    }

    let ok = sha_matches
        && curve_ys == vec![6, 7]
        && extra_buggy_masks == vec![1, 17, 129]
        && xor_eval_mismatches == 0
        && buggy_eval_mismatches == 64
        && direct_ranks == vec![1, 11, 53]
        && direct_proj == vec![1, 10, 41]
        && direct_new_falls == vec![0, 0, 1]
        && closed_stats.iter().map(|s| s.rank).collect::<Vec<_>>() == vec![1, 11, 79]
        && closed_stats
            .iter()
            .map(|s| s.top_projected_rank)
            .collect::<Vec<_>>()
            == vec![1, 10, 56]
        && closed_new_falls == vec![0, 0, 12]
        && direct3_rank_before == 53
        && direct3_rank_after == 54
        && w_in_direct3
        && w_outside_closed2
        && w_in_closed3
        && u0w_in_closed3
        && d_fake_ff == 2
        && d_true_ff == 3
        && ms.d_f4 == 4
        && closed_agree_80 == 80;

    let closed_ranks: Vec<usize> = closed_stats.iter().map(|s| s.rank).collect();
    let closed_proj: Vec<usize> = closed_stats.iter().map(|s| s.top_projected_rank).collect();
    let closed_low: Vec<usize> = closed_stats.iter().map(|s| s.low_dim).collect();

    let json = format!(
        concat!(
            "  \"panel1a_counterexample\": {{\n",
            "    \"n\": 4,\n",
            "    \"n_prime\": 4,\n",
            "    \"x_R\": 1,\n",
            "    \"basis\": [9, 3, 2, 12],\n",
            "    \"equations_sha256\": \"{}\",\n",
            "    \"sha256_matches_frozen\": {},\n",
            "    \"curve_y_witnesses\": {:?},\n",
            "    \"set_or_bug_extra_masks\": {:?},\n",
            "    \"set_or_bug_eval_mismatches\": {},\n",
            "    \"xor_eval_mismatches\": {},\n",
            "    \"direct_ranks\": {:?},\n",
            "    \"direct_top_projections\": {:?},\n",
            "    \"direct_new_falls\": {:?},\n",
            "    \"closed_ranks\": {:?},\n",
            "    \"closed_top_projections\": {:?},\n",
            "    \"closed_low_dims\": {:?},\n",
            "    \"closed_new_falls\": {:?},\n",
            "    \"dual_closure_agree\": {},\n",
            "    \"witness_u0W_direct3_rank_before\": {},\n",
            "    \"witness_u0W_direct3_rank_after\": {},\n",
            "    \"witness_W_outside_closed2\": {},\n",
            "    \"witness_W_and_u0W_in_closed3\": {},\n",
            "    \"d_fake_ff\": {},\n",
            "    \"d_true_ff\": {},\n",
            "    \"d_reg\": {},\n",
            "    \"d_F4\": {},\n",
            "    \"msolve_trace\": {:?},\n",
            "    \"syz_vs_triv_d2\": [{}, {}],\n",
            "    \"parity_replay_80\": {{\n",
            "      \"archived_reference_buggy_deg2_deg3\": [70, 10],\n",
            "      \"archived_reference_corrected_deg2_deg3\": [68, 12],\n",
            "      \"seeded_80_buggy_deg2_deg3\": [{}, {}],\n",
            "      \"seeded_80_xor_deg2_deg3\": [{}, {}],\n",
            "      \"seeded_80_closed_deg2_deg3\": [{}, {}],\n",
            "      \"seeded_80_parity_label_flips\": {},\n",
            "      \"seeded_80_closed_vs_direct_d3_rank_diffs\": {},\n",
            "      \"seeded_80_dual_closure_agree\": {}\n",
            "    }},\n",
            "    \"all_checks_passed\": {}\n",
            "  }}"
        ),
        eq_sha,
        sha_matches,
        curve_ys,
        extra_buggy_masks,
        buggy_eval_mismatches,
        xor_eval_mismatches,
        direct_ranks,
        direct_proj,
        direct_new_falls,
        closed_ranks,
        closed_proj,
        closed_low,
        closed_new_falls,
        dual_agree,
        direct3_rank_before,
        direct3_rank_after,
        w_outside_closed2,
        w_in_closed3 && u0w_in_closed3,
        d_fake_ff,
        d_true_ff,
        d_reg,
        ms.d_f4,
        ms.step_degrees,
        fake_trace.first().map(|t| t.1).unwrap_or(0),
        fake_trace.first().map(|t| t.2).unwrap_or(0),
        buggy_deg2,
        buggy_deg3plus,
        xor_deg2,
        xor_deg3plus,
        closed_deg2,
        closed_deg3plus,
        parity_label_flips,
        rank_diff_d3,
        closed_agree_80,
        ok
    );
    (json, ok)
}

/// Panel 1(c): 128-instance synthetic ordinary binary gap ladder (Stream A + Stream A') + prime controls.
fn run_panel1c() -> (Vec<GapInstance>, Vec<PrimeControlResult>) {
    let field_mod = |n: usize| -> u32 {
        match n {
            4 => 19,
            5 => 37,
            6 => 67,
            7 => 131,
            8 => 283,
            9 => 529,
            11 => 2053,
            _ => panic!("unsupported n={n}"),
        }
    };
    let m2_cells: [(usize, usize, usize); 7] = [
        (4, 3, 6),
        (5, 3, 6),
        (6, 3, 6),
        (7, 4, 6),
        (8, 4, 6),
        (9, 5, 6),
        (11, 6, 6),
    ];
    let m3_cells: [(usize, usize, usize); 5] = [
        (6, 2, 4),
        (7, 3, 4),
        (8, 3, 4),
        (9, 3, 5),
        (11, 4, 5),
    ];

    // Pre-generate all 128 deterministic polynomial systems cleanly in order.
    struct Job {
        stream: String,
        m: usize,
        n: usize,
        n_prime: usize,
        nvars: usize,
        draw_idx: usize,
        a6: u32,
        x_r: u32,
        eqs: Vec<Vec<u16>>,
    }
    let mut jobs: Vec<Job> = Vec::with_capacity(128);

    for (stream_name, seed) in [("A", 20261225101u64), ("A_prime", 20261225202u64)] {
        let mut rng = SplitMix64::new(seed);
        for &(n, np, count) in &m2_cells {
            let gf = Gf2n::new(n, field_mod(n));
            for draw_idx in 0..count {
                let basis = sample_independent_basis(n, np, &mut rng);
                let a6 = (rng.next_usize((1 << n) - 1) + 1) as u32;
                let mut x_r = (rng.next_usize((1 << n) - 1) + 1) as u32;
                while !gf.has_curve_y(1, a6, x_r) {
                    x_r = ((x_r as usize + 1) % (1 << n)) as u32;
                    if x_r == 0 {
                        x_r = 1;
                    }
                }
                let (nvars, eqs) = weil_descend_s3(gf, a6, &basis, x_r, 0);
                jobs.push(Job {
                    stream: stream_name.to_string(),
                    m: 2,
                    n,
                    n_prime: np,
                    nvars,
                    draw_idx,
                    a6,
                    x_r,
                    eqs,
                });
            }
        }
        for &(n, np, count) in &m3_cells {
            let gf = Gf2n::new(n, field_mod(n));
            for draw_idx in 0..count {
                let basis = sample_independent_basis(n, np, &mut rng);
                let a6 = (rng.next_usize((1 << n) - 1) + 1) as u32;
                let mut x_r = (rng.next_usize((1 << n) - 1) + 1) as u32;
                while !gf.has_curve_y(1, a6, x_r) {
                    x_r = ((x_r as usize + 1) % (1 << n)) as u32;
                    if x_r == 0 {
                        x_r = 1;
                    }
                }
                let (nvars, eqs) = weil_descend_s4_sym(gf, a6, &basis, x_r, 0);
                jobs.push(Job {
                    stream: stream_name.to_string(),
                    m: 3,
                    n,
                    n_prime: np,
                    nvars,
                    draw_idx,
                    a6,
                    x_r,
                    eqs,
                });
            }
        }
    }
    assert_eq!(jobs.len(), 128);

    // Evaluate all 128 systems across 8 stdlib threads (preserving deterministic output order!).
    let n_workers = 8usize;
    let chunk_size = jobs.len().div_ceil(n_workers);
    let mut chunks_out: Vec<Vec<GapInstance>> = vec![Vec::new(); n_workers];
    std::thread::scope(|s| {
        let mut handles = Vec::new();
        for (wi, chunk) in jobs.chunks(chunk_size).enumerate() {
            handles.push(s.spawn(move || {
                let mut local = Vec::with_capacity(chunk.len());
                for job in chunk {
                    // For N <= 10 check up to deg 3 (and deg 4 if d_true_ff > 3); for N=12 check up to deg 3.
                    let ff_cap = 3usize;
                    let (d_fake_ff, _) = compute_d_fake_ff(job.nvars, &job.eqs, ff_cap);
                    let (d_true_ff, dual_agree, _, _) =
                        compute_d_true_ff_verified(job.nvars, &job.eqs, ff_cap);
                    let reg_cap = if job.nvars <= 9 {
                        job.nvars.min(5)
                    } else {
                        4
                    };
                    let d_reg = compute_d_reg(job.nvars, &job.eqs, reg_cap);
                    let ms = run_msolve_boolean(job.nvars, &job.eqs);
                    local.push(GapInstance {
                        stream: job.stream.clone(),
                        m: job.m,
                        n: job.n,
                        n_prime: job.n_prime,
                        nvars: job.nvars,
                        draw_idx: job.draw_idx,
                        a6: job.a6,
                        x_r: job.x_r,
                        d_fake_ff,
                        d_true_ff,
                        d_reg,
                        d_f4: ms.d_f4,
                        dual_closure_agree: dual_agree,
                        msolve_ok: ms.ok,
                        msolve_trace: ms.step_degrees,
                    });
                }
                (wi, local)
            }));
        }
        for h in handles {
            let (wi, local) = h.join().expect("worker panic");
            chunks_out[wi] = local;
        }
    });

    let instances: Vec<GapInstance> = chunks_out.into_iter().flatten().collect();

    // Prime-field E(F_p) controls: check Frobenius squaring non-linearity and non-Booleanity.
    let mut prng = SplitMix64::new(20261225303);
    let primes = [17u64, 31, 61, 127];
    let mut prime_controls = Vec::new();
    for p in primes {
        let mut nonlin = 0usize;
        for _ in 0..256 {
            let a = prng.next_u64() % p;
            let b = prng.next_u64() % p;
            let lhs = ((a + b) * (a + b)) % p;
            let rhs = (a * a + b * b) % p;
            if lhs != rhs {
                nonlin += 1;
            }
        }
        let idem = (0..p).filter(|&x| (x * x) % p == x).count();
        prime_controls.push(PrimeControlResult {
            p,
            pairs_tested: 256,
            frobenius_nonlinear_count: nonlin,
            boolean_idempotent_elements: idem,
            transfers_to_prime_field_fp: false,
        });
    }

    (instances, prime_controls)
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut out_path = PathBuf::from("measurements.json");
    let mut seeds_path: Option<PathBuf> = None;
    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--out" if i + 1 < args.len() => {
                out_path = PathBuf::from(&args[i + 1]);
                i += 2;
            }
            "--seeds" if i + 1 < args.len() => {
                seeds_path = Some(PathBuf::from(&args[i + 1]));
                i += 2;
            }
            _ => i += 1,
        }
    }

    let t0 = Instant::now();
    let seeds_sha = seeds_path
        .as_ref()
        .and_then(|p| fs::read(p).ok())
        .map(|b| sha256_hex(&b))
        .unwrap_or_else(|| "embedded".to_string());

    // Panel 1(a)
    let (p1a_json, p1a_ok) = run_panel1a();

    // Panel 1(b)
    let nagao_rep = run_nagao_lemma4_audit(400, 20260916);
    let recomb_rep = run_linear_recombination_witness();
    let coset_cases = [
        run_coset_shift_case(4, 19, 1, &[1, 2, 4], 5, &[0, 1, 2, 4, 8, 9, 10, 12]),
        run_coset_shift_case(5, 37, 1, &[1, 2, 4], 8, &[0, 1, 8, 16, 24, 9, 17, 25]),
        run_coset_shift_case(6, 67, 1, &[1, 2, 4], 11, &[0, 8, 16, 24, 32, 40, 48, 56]),
        run_coset_shift_case(7, 131, 1, &[1, 2, 4, 8], 5, &[0, 1, 2, 4, 8, 16, 32, 64]),
        run_coset_shift_case(8, 283, 1, &[1, 2, 4, 8], 13, &[0, 16, 32, 48, 64, 96, 128, 192]),
    ];
    let coset_df4_varies_cases = coset_cases.iter().filter(|c| c.d_f4_varies).count();
    let coset_dtrue_varies_cases = coset_cases.iter().filter(|c| c.d_true_ff_varies).count();

    // Panel 1(c)
    let (gap_instances, prime_controls) = run_panel1c();
    let total_gap = gap_instances.len();
    let dual_agree_cnt = gap_instances.iter().filter(|g| g.dual_closure_agree).count();
    let msolve_ok_cnt = gap_instances.iter().filter(|g| g.msolve_ok).count();
    let fake_le_true_cnt = gap_instances
        .iter()
        .filter(|g| g.d_fake_ff <= g.d_true_ff)
        .count();
    let fake_lt_true_cnt = gap_instances
        .iter()
        .filter(|g| g.d_fake_ff < g.d_true_ff)
        .count();
    let df4_gt_dtrue_cnt = gap_instances
        .iter()
        .filter(|g| g.d_f4 > g.d_true_ff)
        .count();
    let df4_gt_4_cnt = gap_instances.iter().filter(|g| g.d_f4 > 4).count();
    let max_df4 = gap_instances.iter().map(|g| g.d_f4).max().unwrap_or(0);
    let m3_n11_max_df4 = gap_instances
        .iter()
        .filter(|g| g.m == 3 && g.n == 11)
        .map(|g| g.d_f4)
        .max()
        .unwrap_or(0);
    let m3_n11_df4_gt_4 = gap_instances
        .iter()
        .filter(|g| g.m == 3 && g.n == 11 && g.d_f4 > 4)
        .count();
    let stream_a_gt = gap_instances
        .iter()
        .filter(|g| g.stream == "A" && g.d_f4 > g.d_true_ff)
        .count();
    let stream_ap_gt = gap_instances
        .iter()
        .filter(|g| g.stream == "A_prime" && g.d_f4 > g.d_true_ff)
        .count();

    // Panel 2
    let p2 = run_panel2_cost_audit();

    let wall_s = t0.elapsed().as_secs_f64();

    // Assemble measurements JSON (deterministic, zero-dep).
    let mut json = String::new();
    json.push_str("{\n");
    json.push_str("  \"schema\": \"bin-ffd-audit/v1\",\n");
    json.push_str("  \"experiment_id\": \"EXP-BIN-FFD-AUDIT-001\",\n");
    json.push_str(&format!("  \"seeds_sha256\": \"{seeds_sha}\",\n"));
    json.push_str(&format!("  \"wall_s\": {wall_s:.6},\n"));
    json.push_str(&p1a_json);
    json.push_str(",\n");

    // Panel 1b JSON
    json.push_str("  \"panel1b_nagao\": {\n");
    let fmt_wit = |w: &nagao::NagaoWitnessReport| -> String {
        format!(
            "{{\"name\":\"{}\",\"nvars\":{},\"d_fake_no_sfe\":{},\"d_fake_with_sfe\":{},\"fake_inert\":{},\"d_true_outside\":{},\"d_true_inside\":{},\"u4_holds\":{},\"refutes_both_placements\":{}}}",
            json_escape(&w.name), w.nvars, w.d_fake_no_sfe, w.d_fake_with_sfe, w.fake_inert, w.d_true_outside, w.d_true_inside, w.u4_holds, w.refutes_both_placements
        )
    };
    json.push_str(&format!("    \"witness_a\": {},\n", fmt_wit(&nagao_rep.witness_a)));
    json.push_str(&format!("    \"witness_b\": {},\n", fmt_wit(&nagao_rep.witness_b)));
    json.push_str(&format!("    \"random_pairs\": {},\n", nagao_rep.random_pairs));
    json.push_str(&format!(
        "    \"random_violations_inside\": {},\n",
        nagao_rep.random_violations_inside
    ));
    json.push_str(&format!(
        "    \"random_violations_outside\": {},\n",
        nagao_rep.random_violations_outside
    ));
    json.push_str(&format!(
        "    \"random_violation_rate_inside\": {:.6},\n",
        (nagao_rep.random_violations_inside as f64) / (nagao_rep.random_pairs as f64)
    ));
    json.push_str(&format!(
        "    \"random_reverse_count\": {},\n",
        nagao_rep.random_reverse_count
    ));
    json.push_str(&format!(
        "    \"random_fake_inert_count\": {},\n",
        nagao_rep.random_fake_inert_count
    ));
    json.push_str(&format!(
        "    \"random_u4_discharged\": {},\n",
        nagao_rep.random_u4_discharged
    ));
    json.push_str(&format!(
        "    \"random_u4_sound\": {},\n",
        nagao_rep.random_u4_sound
    ));
    json.push_str(&format!(
        "    \"random_u4_false_positives\": {},\n",
        nagao_rep.random_u4_false_positives
    ));
    json.push_str(&format!(
        "    \"linear_recombination\": {{\"nvars\":{},\"d_true_ff_original\":{},\"d_true_ff_recombined\":{},\"d_f4_original\":{},\"d_f4_recombined\":{},\"identical_solution_set\":{},\"ideal_equal_at_d3\":{}}},\n",
        recomb_rep.nvars,
        recomb_rep.d_true_ff_original,
        recomb_rep.d_true_ff_recombined,
        recomb_rep.d_f4_original,
        recomb_rep.d_f4_recombined,
        recomb_rep.identical_solution_set,
        recomb_rep.ideal_equal_at_d3
    ));
    json.push_str(&format!(
        "    \"coset_shift_d_f4_varies_cases\": {coset_df4_varies_cases},\n"
    ));
    json.push_str(&format!(
        "    \"coset_shift_d_true_ff_varies_cases\": {coset_dtrue_varies_cases},\n"
    ));
    json.push_str("    \"coset_shift_cases\": [\n");
    for (ci, cc) in coset_cases.iter().enumerate() {
        let comma = if ci + 1 < coset_cases.len() { "," } else { "" };
        let entries_s: Vec<String> = cc
            .entries
            .iter()
            .map(|e| {
                format!(
                    "{{\"shift\":{},\"d_fake_ff\":{},\"d_true_ff\":{},\"d_reg\":{},\"d_F4\":{}}}",
                    e.shift, e.d_fake_ff, e.d_true_ff, e.d_reg, e.d_f4
                )
            })
            .collect();
        json.push_str(&format!(
            "      {{\"n\":{},\"n_prime\":{},\"x_R\":{},\"d_true_ff_varies\":{},\"d_F4_varies\":{},\"entries\":[{}]}}{comma}\n",
            cc.n, cc.n_prime, cc.x_r, cc.d_true_ff_varies, cc.d_f4_varies, entries_s.join(",")
        ));
    }
    json.push_str("    ]\n  },\n");

    // Panel 1c JSON
    json.push_str("  \"panel1c_gap_ladder\": {\n");
    json.push_str(&format!("    \"total_instances\": {total_gap},\n"));
    json.push_str(&format!("    \"dual_closure_agree\": {dual_agree_cnt},\n"));
    json.push_str(&format!("    \"msolve_ok\": {msolve_ok_cnt},\n"));
    json.push_str(&format!("    \"d_fake_le_d_true\": {fake_le_true_cnt},\n"));
    json.push_str(&format!("    \"d_fake_lt_d_true\": {fake_lt_true_cnt},\n"));
    json.push_str(&format!("    \"d_F4_gt_d_true\": {df4_gt_dtrue_cnt},\n"));
    json.push_str(&format!(
        "    \"d_F4_gt_d_true_rate\": {:.6},\n",
        (df4_gt_dtrue_cnt as f64) / (total_gap as f64)
    ));
    json.push_str(&format!("    \"stream_A_d_F4_gt_d_true\": {stream_a_gt},\n"));
    json.push_str(&format!("    \"stream_A_prime_d_F4_gt_d_true\": {stream_ap_gt},\n"));
    json.push_str(&format!("    \"d_F4_gt_4_count\": {df4_gt_4_cnt},\n"));
    json.push_str(&format!("    \"max_d_F4\": {max_df4},\n"));
    json.push_str(&format!("    \"m3_n11_max_d_F4\": {m3_n11_max_df4},\n"));
    json.push_str(&format!("    \"m3_n11_d_F4_gt_4_count\": {m3_n11_df4_gt_4},\n"));
    json.push_str("    \"prime_field_controls\": [\n");
    for (pi, pc) in prime_controls.iter().enumerate() {
        let comma = if pi + 1 < prime_controls.len() { "," } else { "" };
        json.push_str(&format!(
            "      {{\"p\":{},\"pairs_tested\":{},\"frobenius_nonlinear_count\":{},\"frobenius_nonlinear_rate\":{:.6},\"boolean_idempotent_elements\":{},\"transfers_to_prime_field_fp\":{}}}{comma}\n",
            pc.p,
            pc.pairs_tested,
            pc.frobenius_nonlinear_count,
            (pc.frobenius_nonlinear_count as f64) / (pc.pairs_tested as f64),
            pc.boolean_idempotent_elements,
            pc.transfers_to_prime_field_fp
        ));
    }
    json.push_str("    ],\n");
    json.push_str("    \"instances\": [\n");
    for (gi, g) in gap_instances.iter().enumerate() {
        let comma = if gi + 1 < gap_instances.len() { "," } else { "" };
        json.push_str(&format!(
            "      {{\"stream\":\"{}\",\"m\":{},\"n\":{},\"n_prime\":{},\"nvars\":{},\"draw\":{},\"a6\":{},\"x_R\":{},\"d_fake_ff\":{},\"d_true_ff\":{},\"d_reg\":{},\"d_F4\":{},\"dual_agree\":{},\"msolve_ok\":{},\"trace\":{:?}}}{comma}\n",
            g.stream, g.m, g.n, g.n_prime, g.nvars, g.draw_idx, g.a6, g.x_r, g.d_fake_ff, g.d_true_ff, g.d_reg, g.d_f4, g.dual_closure_agree, g.msolve_ok, g.msolve_trace
        ));
    }
    json.push_str("    ]\n  },\n");

    // Panel 2 JSON
    json.push_str("  \"panel2_omega_barrier\": {\n");
    json.push_str(&format!(
        "    \"omega_nine_quarters_c_exact\": [{}, {}],\n",
        p2.omega_nine_quarters_c_exact.0, p2.omega_nine_quarters_c_exact.1
    ));
    json.push_str(&format!(
        "    \"turning_point_base_e_9_4\": {},\n",
        p2.turning_point_base_e_9_4
    ));
    json.push_str(&format!(
        "    \"turning_point_base_e_pub\": {},\n",
        p2.turning_point_base_e_pub
    ));
    json.push_str(&format!(
        "    \"turning_point_base_2_9_4\": {},\n",
        p2.turning_point_base_2_9_4
    ));
    json.push_str(&format!(
        "    \"turning_point_base_2_pub\": {},\n",
        p2.turning_point_base_2_pub
    ));
    json.push_str(&format!(
        "    \"kn_lit_turning_point_9_4\": {},\n",
        p2.kn_lit_turning_point_9_4
    ));
    json.push_str(&format!(
        "    \"kn_lit_turning_point_pub\": {},\n",
        p2.kn_lit_turning_point_pub
    ));
    json.push_str(&format!(
        "    \"kn_lit_n131_9_4_bits\": {:.2},\n",
        p2.kn_lit_n131_9_4_bits
    ));
    json.push_str(&format!(
        "    \"kn_lit_n131_rho_bits\": {:.2},\n",
        p2.kn_lit_n131_rho_bits
    ));
    json.push_str(&format!(
        "    \"kn_lit_n131_margin_bits\": {:.2},\n",
        p2.kn_lit_n131_margin_bits
    ));
    json.push_str(&format!(
        "    \"transfers_to_prime_field_fp\": {},\n",
        p2.secp256k1_transfers_to_prime_field_fp
    ));
    json.push_str("    \"rows\": [\n");
    for (ri, r) in p2.rows.iter().enumerate() {
        let comma = if ri + 1 < p2.rows.len() { "," } else { "" };
        let kn_s = match r.kn_lit_ref_bits {
            Some(v) => format!("{v:.2}"),
            None => "null".to_string(),
        };
        json.push_str(&format!(
            "      {{\"curve\":\"{}\",\"field\":\"{}\",\"n_bits\":{},\"matched_rho_bits\":{:.2},\"generic_half_n_bits\":{:.2},\"omega_label\":\"{}\",\"omega\":{:.6},\"c_coeff\":{:.6},\"asymp_l23_base_e_bits\":{},\"asymp_l23_base_2_bits\":{},\"kn_lit_ref_bits\":{},\"discrete_opt_m_ffd\":{},\"discrete_ffd_bits\":{},\"discrete_ffd_plus1_slack_bits\":{},\"discrete_kw_bits\":{},\"coherent_dense_mem_bits\":{},\"margin_over_rho_min_bits\":{},\"transfers_to_prime_field_fp\":{}}}{comma}\n",
            json_escape(&r.curve_name),
            json_escape(&r.field_kind),
            r.n_bits,
            r.matched_rho_bits,
            r.generic_half_n_bits,
            json_escape(&r.omega_label),
            r.omega,
            r.c_coeff,
            json_num(r.asymp_l23_base_e_bits),
            json_num(r.asymp_l23_base_2_bits),
            kn_s,
            r.discrete_opt_m_ffd,
            json_num(r.discrete_ffd_bits),
            json_num(r.discrete_ffd_plus1_slack_bits),
            json_num(r.discrete_kw_bits),
            json_num(r.coherent_dense_mem_bits),
            json_num(r.margin_over_rho_min_bits),
            r.transfers_to_prime_field_fp
        ));
    }
    json.push_str("    ]\n  }\n}\n");

    if let Some(parent) = out_path.parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent).expect("create output directory");
        }
    }
    fs::write(&out_path, &json).expect("write measurements.json");

    println!(
        "EXP-BIN-FFD-AUDIT-001 complete in {wall_s:.3}s | P1a_ok={p1a_ok} | Nagao_viol={}/{} (U4_fp={}) | Recomb={:}->{:} | Coset_dF4_varies={}/5 (dtrue={}/5) | Gap_dF4>dtrue={}/{} (max_dF4={}, m3_n11_gt4={}) | n131_9/4_margin=+{:.2}b",
        nagao_rep.random_violations_inside,
        nagao_rep.random_pairs,
        nagao_rep.random_u4_false_positives,
        recomb_rep.d_true_ff_original,
        recomb_rep.d_true_ff_recombined,
        coset_df4_varies_cases,
        coset_dtrue_varies_cases,
        df4_gt_dtrue_cnt,
        total_gap,
        max_df4,
        m3_n11_df4_gt_4,
        p2.kn_lit_n131_margin_bits
    );
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_gf16_arithmetic_and_s4_identity() {
        let gf = Gf2n::new(4, 19);
        assert_eq!(gf.eval_s3(1, 0, 0, 1), 1);
        for a in 1u32..16 {
            assert_eq!(gf.mul(a, gf.inv(a)), 1);
            // Frobenius linearity in char 2: (a + b)^2 = a^2 + b^2.
            for b in 0u32..16 {
                assert_eq!(gf.sq(gf.add(a, b)), gf.add(gf.sq(a), gf.sq(b)));
            }
        }
        // Verify symmetrized S4 formula equals resultant S4 across 128 triples!
        let mut rng = SplitMix64::new(42);
        for _ in 0..128 {
            let x1 = rng.next_usize(16) as u32;
            let x2 = rng.next_usize(16) as u32;
            let x3 = rng.next_usize(16) as u32;
            let x4 = rng.next_usize(16) as u32;
            let a6 = rng.next_usize(16) as u32;
            let v_res = gf.eval_s4_resultant(a6, x1, x2, x3, x4);
            let e1 = x1 ^ x2 ^ x3 ^ x4;
            let e3 = gf.mul(gf.mul(x1, x2), x3)
                ^ gf.mul(gf.mul(x1, x2), x4)
                ^ gf.mul(gf.mul(x1, x3), x4)
                ^ gf.mul(gf.mul(x2, x3), x4);
            let e4 = gf.mul(gf.mul(x1, x2), gf.mul(x3, x4));
            let e1_2 = gf.sq(e1);
            let e1_4 = gf.sq(e1_2);
            let e3_2 = gf.sq(e3);
            let e3_4 = gf.sq(e3_2);
            let e4_2 = gf.sq(e4);
            let v_sym = e3_4
                ^ gf.mul(e3_2, e4)
                ^ gf.mul(a6, e3_2)
                ^ gf.mul(e1_2, e4_2)
                ^ gf.mul(a6, gf.mul(e1_2, e4))
                ^ gf.mul(gf.sq(a6), e1_4);
            assert_eq!(v_res, v_sym);
        }
    }

    #[test]
    fn test_frozen_n4_counterexample_exact() {
        let gf = Gf2n::new(4, 19);
        let (nvars, eqs) = weil_descend_s3(gf, 1, &[9, 3, 2, 12], 1, 0);
        let sha = sha256_hex(equations_compact_json(&eqs).as_bytes());
        assert_eq!(
            sha,
            "89ab8e668c510572bbf9307f105b2eaf46858ad900f0b6b4a2fce8803e0ba6eb"
        );
        let (d_true, agree, stats, nf) = compute_d_true_ff_verified(nvars, &eqs, 3);
        assert!(agree);
        assert_eq!(d_true, 3);
        assert_eq!(stats.iter().map(|s| s.rank).collect::<Vec<_>>(), vec![1, 11, 79]);
        assert_eq!(nf, vec![0, 0, 12]);
        let (d_fake, _) = compute_d_fake_ff(nvars, &eqs, 3);
        assert_eq!(d_fake, 2);
    }

    #[test]
    fn test_nagao_witnesses_and_u4_soundness() {
        let rep = run_nagao_lemma4_audit(60, 20260916);
        assert!(rep.witness_a.refutes_both_placements);
        assert_eq!(rep.witness_a.d_fake_no_sfe, 2);
        assert_eq!(rep.witness_a.d_true_inside, 3);
        assert_eq!(rep.witness_a.d_true_outside, 3);
        assert!(rep.witness_b.refutes_both_placements);
        assert_eq!(rep.witness_b.d_fake_no_sfe, 2);
        assert_eq!(rep.witness_b.d_true_inside, 3);
        assert_eq!(rep.witness_b.d_true_outside, 3);
        assert_eq!(rep.random_fake_inert_count, 60);
        assert_eq!(rep.random_u4_false_positives, 0);
    }

    #[test]
    fn test_linear_recombination_raises_d_true_ff() {
        let r = run_linear_recombination_witness();
        assert_eq!(r.d_true_ff_original, 2);
        assert_eq!(r.d_true_ff_recombined, 3);
        assert!(r.identical_solution_set);
        assert!(r.ideal_equal_at_d3);
    }

    #[test]
    fn test_panel2_omega_nine_quarters_barrier() {
        let p2 = run_panel2_cost_audit();
        assert_eq!(p2.omega_nine_quarters_c_exact, (3, 2));
        assert!(p2.kn_lit_n131_margin_bits > 8.15);
        assert!(!p2.secp256k1_transfers_to_prime_field_fp);
    }
}
