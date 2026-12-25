//! Integration & Cold End-to-End Verification Suite for Arithmetic Tensor-Jet & Catalecticant
//! Smoothness (ATJCS) Pure Algebraic Index Calculus (`cryptanalysis::atjcs_tensor_jet_ic`).

use cryptanalysis_suite::cryptanalysis::atjcs_tensor_jet_ic::{
    add_mod, build_squarefree_radical_poly, classify_and_extract_catalecticant_lps,
    contract_catalecticant_radical, division_polynomial_jets, ec_mul_counted, mod_norm, mul_mod,
    pow_mod, solve_atjcs_pure_ic, sub_mod, verify_ordinary_prime_curve, AffinePointFp,
    AtjcsOptions, CatalecticantDecomposition, GOLOMB8_SIDON_JETS, S64_CROSS_POLYTOPE_BIJETS,
};

/// Coordinate-input Pure-IC evaluator `eval_point(E, G, Q)` returning recovered `d = log_G(Q) mod r`.
pub fn eval_point(e: (u64, i128, i128, u64), g: AffinePointFp, q: AffinePointFp) -> Result<u64, String> {
    let (p, a, b, r) = e;
    let l_max = ((0.44 * (r as f64).sqrt()) as u64).max(8);
    let opts = AtjcsOptions {
        rank_b: 1,
        m_jets: 32,
        l_max,
        seed: 20261212,
        threads: 4,
        streams_per_thread: 32,
        stage2_dual_target: true,
        min_embedding_degree: 50,
    };
    let rec = solve_atjcs_pure_ic(p, a, b, r, g, q, opts)?;
    Ok(rec.recovered_dlog)
}

#[test]
fn ordinary_curve_gate_rejects_special_cm_and_admits_48_50_52bit_frontiers() {
    let g = AffinePointFp::new(1, 1);
    assert!(verify_ordinary_prime_curve(1039, 0, 7, 1009, g, 10).is_err());
    assert!(verify_ordinary_prime_curve(1039, -3, 0, 1040, g, 10).is_err());
    assert!(verify_ordinary_prime_curve(1039, -3, 2, 1039, g, 10).is_err());

    let frontiers = [
        (140_737_488_355_369u64, -3i128, 175i128, 140_737_502_297_011u64, 134_780_929_624_153u64, 3u64, 63_922_915_031_400u64),
        (562_949_953_421_503, -3, 125, 562_949_932_762_303, 152_332_722_176_089, 1, 264_029_792_685_157),
        (2_251_799_813_685_269, -3, 35, 2_251_799_806_317_533, 271_101_206_070_211, 2, 952_020_261_852_702),
    ];
    for (p, a, b, r, exp_j, gx, gy) in frontiers {
        let cert = verify_ordinary_prime_curve(p, a, b, r, AffinePointFp::new(gx, gy), 50)
            .expect("48/50/52-bit frontier curve must pass admissibility gate");
        assert_eq!(cert.j_invariant, exp_j);
        assert_ne!(cert.j_invariant, 0);
        assert_ne!(cert.j_invariant, 1728);
        assert_ne!(cert.cm_fundamental_disc, -3);
        assert_ne!(cert.cm_fundamental_disc, -4);
    }
}

#[test]
fn golomb8_sidon_and_s64_cross_polytope_spectra_invariants() {
    // 1. All 28 positive differences of Golomb-8 [1,2,5,10,16,23,33,35] are unique.
    let mut diffs = Vec::new();
    for i in 0..GOLOMB8_SIDON_JETS.len() {
        for j in (i + 1)..GOLOMB8_SIDON_JETS.len() {
            diffs.push(GOLOMB8_SIDON_JETS[j] - GOLOMB8_SIDON_JETS[i]);
        }
    }
    diffs.sort_unstable();
    diffs.dedup();
    assert_eq!(diffs.len(), 28);

    // 2. All 64 Cross-Polytope Bi-Jet vectors are non-zero, antipodal-free, and ||k||_1 <= 8.
    for (i, &(x1, y1)) in S64_CROSS_POLYTOPE_BIJETS.iter().enumerate() {
        assert!(x1 != 0 || y1 != 0);
        assert!(x1.abs() + y1.abs() <= 8);
        for (j, &(x2, y2)) in S64_CROSS_POLYTOPE_BIJETS.iter().enumerate() {
            if i != j {
                assert!(x1 != x2 || y1 != y2);
            }
            assert!(x1 + x2 != 0 || y1 + y2 != 0);
        }
    }
}

#[test]
fn division_polynomial_jets_match_exact_scalar_multiples_to_64() {
    let p = 40_973u64;
    let a = mod_norm(-3, p);
    let b = 3u64;
    let p0 = AffinePointFp::new(1, 1);
    let mut m1 = 0u64;
    let mut i1 = 0u64;
    let jets = division_polynomial_jets(p0, 64, a, b, p, &mut m1, &mut i1).expect("div poly jets");
    assert_eq!(jets.len(), 64);
    for (idx, &jk) in jets.iter().enumerate() {
        let mut m2 = 0u64;
        let mut i2 = 0u64;
        let expected = ec_mul_counted((idx + 1) as u64, p0, a, p, &mut m2, &mut i2);
        assert_eq!(jk, expected);
    }
}

#[test]
fn catalecticant_nilradical_annihilates_multiplicities_across_0_to_3_lps() {
    let p = 655_373u64;
    let fb = [3u64, 14, 27, 52, 89, 131];
    let mults = [5u64, 11, 2, 29, 17, 41];
    let rad = build_squarefree_radical_poly(&fb, p);

    let mk_ps = |lps: &[u64]| -> Vec<u64> {
        (0..14)
            .map(|m| {
                let mut acc = 0u64;
                for (&ar, &kr) in fb.iter().zip(mults.iter()) {
                    acc = add_mod(acc, mul_mod(kr, pow_mod(ar, m, p), p), p);
                }
                for &bt in lps {
                    acc = add_mod(acc, pow_mod(bt, m, p), p);
                }
                acc
            })
            .collect()
    };

    assert_eq!(
        classify_and_extract_catalecticant_lps(&contract_catalecticant_radical(&mk_ps(&[]), &rad, p), p).unwrap(),
        CatalecticantDecomposition::Smooth0Lp
    );
    assert_eq!(
        classify_and_extract_catalecticant_lps(&contract_catalecticant_radical(&mk_ps(&[777]), &rad, p), p).unwrap(),
        CatalecticantDecomposition::SingleLp { beta1: 777 }
    );
    let hs2 = contract_catalecticant_radical(&mk_ps(&[501, 919]), &rad, p);
    assert_eq!(
        classify_and_extract_catalecticant_lps(&hs2, p).unwrap(),
        CatalecticantDecomposition::DoubleLpQuadratic {
            q0: mul_mod(501, 919, p),
            q1: sub_mod(0, 501 + 919, p),
        }
    );
    let hs3 = contract_catalecticant_radical(&mk_ps(&[211, 613, 1409]), &rad, p);
    if let CatalecticantDecomposition::TripleLpCubic { q0, q1, q2 } =
        classify_and_extract_catalecticant_lps(&hs3, p).unwrap()
    {
        for root in [211u64, 613, 1409] {
            let r2 = mul_mod(root, root, p);
            let r3 = mul_mod(r2, root, p);
            let val = add_mod(add_mod(r3, mul_mod(q2, r2, p), p), add_mod(mul_mod(q1, root, p), q0, p), p);
            assert_eq!(val, 0);
        }
    } else {
        panic!("Expected TripleLpCubic");
    }
}

#[test]
fn end_to_end_cold_atjcs_pure_ic_ladder_12_to_34_bits() {
    let ladder = [
        (2_579u64, -3i128, 22i128, 2_521u64, 614u64, 2_198u64, 975u64, 18u64, 12usize, 1usize),
        (40_973, -3, 3, 41_227, 26_923, 6_848, 15_949, 80, 16, 1),
        (655_373, -3, 9, 655_517, 376_029, 289_748, 253_594, 340, 24, 1),
        (10_485_767, -3, 58, 10_481_771, 9_511_608, 9_532_022, 4_054_991, 1_400, 32, 2),
        (167_772_193, -3, 26, 167_772_491, 31_016_852, 55_154_823, 64_904_686, 5_600, 64, 1),
        (2_147_483_659, -3, 97, 2_147_490_413, 42_887_013, 1_771_189_858, 830_780_962, 21_548, 64, 1),
        (8_589_934_609, -3, 6, 8_589_861_403, 4_013_257_185, 479_687_205, 3_323_085_068, 43_096, 64, 1),
    ];
    for (p, a, b, r, gx, gy, d_sec, l_max, m_j, rank_b) in ladder {
        let g = AffinePointFp::new(gx, gy);
        let mut m = 0;
        let mut iv = 0;
        let q = ec_mul_counted(d_sec, g, mod_norm(a, p), p, &mut m, &mut iv);
        let opts = AtjcsOptions {
            rank_b,
            m_jets: m_j,
            l_max,
            seed: 20261212,
            threads: 8,
            streams_per_thread: 32,
            stage2_dual_target: true,
            min_embedding_degree: 50,
        };
        let rec = solve_atjcs_pure_ic(p, a, b, r, g, q, opts).expect("ATJCS solve");
        assert_eq!(rec.recovered_dlog, d_sec);
    }

    // Also test eval_point(E, G, Q) interface directly on 20-bit curve
    let g20 = AffinePointFp::new(376_029, 289_748);
    let mut m = 0;
    let mut iv = 0;
    let q20 = ec_mul_counted(253_594, g20, mod_norm(-3, 655_373), 655_373, &mut m, &mut iv);
    assert_eq!(eval_point((655_373, -3, 9, 655_517), g20, q20).unwrap(), 253_594);
}
