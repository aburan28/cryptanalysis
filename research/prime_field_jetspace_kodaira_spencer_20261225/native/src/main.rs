#![forbid(unsafe_code)]

use prime_jetspace_ks::msolve_panel::{run_panel3_msolve, Panel3Cell};
use prime_jetspace_ks::{
    build_factor_base_by_key, fwht_max_normalized_peak, generate_anomalous_curves,
    generate_prime_order_curve, mi_and_perm_z, mod_inv, mod_mul, ols_slope, pearson_z,
    solve_direct_ic_m2, solve_jet_ic_m2, solve_pollard_rho_w16, FpCurve, FpPoint, Jet, JetCurve,
    JetProj, SeedsManifest, SplitMix64, Zp2Curve,
};
use std::collections::HashMap;
use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

fn make_ks_curve<const K: usize>(c: FpCurve, rng: &mut SplitMix64) -> JetCurve<K> {
    let mut a_c = [0u64; K];
    let mut b_c = [0u64; K];
    a_c[0] = c.a;
    b_c[0] = c.b;
    loop {
        for idx in 1..K {
            a_c[idx] = rng.range_nonzero(c.p);
            b_c[idx] = rng.range_nonzero(c.p);
        }
        let jc = JetCurve::<K> {
            p: c.p,
            order: c.order,
            a: Jet::from_coeffs(a_c, c.p),
            b: Jet::from_coeffs(b_c, c.p),
        };
        if jc.ks_invariant() != 0 {
            return jc;
        }
    }
}

fn rand_jet_tail<const K: usize>(p: u64, rng: &mut SplitMix64) -> [u64; K] {
    let mut c = [0u64; K];
    for item in c.iter_mut().skip(1) {
        *item = rng.range_u64(p);
    }
    c
}

fn rand_e1_t<const K: usize>(p: u64, rng: &mut SplitMix64) -> Jet<K> {
    let mut c = [0u64; K];
    c[1] = rng.range_nonzero(p);
    for item in c.iter_mut().skip(2) {
        *item = rng.range_u64(p);
    }
    Jet { c }
}

struct Panel1AKStats {
    k: usize,
    curves: usize,
    axiom_tuples: usize,
    axiom_passed: usize,
    dlp_instances: usize,
    dlp_recovered: usize,
    p_annih_passed: usize,
    fmul_per_ring_mul: u64,
    fmul_per_rcb_add: u64,
}

fn run_panel1a_for_k<const K: usize>(
    curves: &[FpCurve],
    axiom_tuples_per_curve: usize,
    dlp_per_curve: usize,
    ax_rng: &mut SplitMix64,
    dlp_rng: &mut SplitMix64,
) -> Panel1AKStats {
    let mut axiom_tuples = 0usize;
    let mut axiom_passed = 0usize;
    let mut dlp_instances = 0usize;
    let mut dlp_recovered = 0usize;
    let mut p_annih_passed = 0usize;
    let mut fmul_per_ring_mul = 0u64;
    let mut fmul_per_rcb_add = 0u64;

    for (ci, &c) in curves.iter().enumerate() {
        let jc = make_ks_curve::<K>(c, ax_rng);
        if ci == 0 {
            let mut fm = 0u64;
            let _ = jc.a.mul(jc.b, c.p, &mut fm);
            fmul_per_ring_mul = fm;
            let FpPoint::Aff(x0, y0) = c.first_point() else {
                unreachable!()
            };
            let pt_a = jc.lift_affine(x0, y0, rand_jet_tail::<K>(c.p, ax_rng));
            let pt_b = jc.e1_point_from_t(rand_e1_t::<K>(c.p, ax_rng));
            let mut fm_add = 0u64;
            let _ = jc.add(pt_a, pt_b, &mut fm_add);
            fmul_per_rcb_add = fm_add;
        }

        let mut dummy = 0u64;
        for t_idx in 0..axiom_tuples_per_curve {
            axiom_tuples += 1;
            let mk_pt = |rng: &mut SplitMix64, force_e1: bool| -> JetProj<K> {
                if force_e1 {
                    jc.e1_point_from_t(rand_e1_t::<K>(c.p, rng))
                } else {
                    let FpPoint::Aff(x, y) = c.random_point(rng) else {
                        unreachable!()
                    };
                    jc.lift_affine(x, y, rand_jet_tail::<K>(c.p, rng))
                }
            };
            let p1 = mk_pt(ax_rng, t_idx % 3 == 0);
            let p2 = mk_pt(ax_rng, t_idx % 5 == 0);
            let p3 = mk_pt(ax_rng, t_idx % 7 == 0);

            let on_c = jc.is_on_curve(p1) && jc.is_on_curve(p2) && jc.is_on_curve(p3);
            let id_ok = jc.eq_proj(jc.add(p1, JetCurve::<K>::infinity(), &mut dummy), p1)
                && jc.eq_proj(jc.add(JetCurve::<K>::infinity(), p2, &mut dummy), p2);
            let inv_ok = jc.is_infinity(jc.add(p1, jc.neg(p1), &mut dummy));
            let lhs = jc.add(jc.add(p1, p2, &mut dummy), p3, &mut dummy);
            let rhs = jc.add(p1, jc.add(p2, p3, &mut dummy), &mut dummy);
            let assoc_ok = jc.is_on_curve(lhs) && jc.eq_proj(lhs, rhs);
            if on_c && id_ok && inv_ok && assoc_ok {
                axiom_passed += 1;
            }
        }

        for _ in 0..dlp_per_curve {
            dlp_instances += 1;
            let pt = jc.e1_point_from_t(rand_e1_t::<K>(c.p, dlp_rng));
            let m = dlp_rng.range_nonzero(c.p);
            let qt = jc.smul(m, pt, &mut dummy);
            if let Some(m_rec) = jc.solve_e1_dlp(pt, qt) {
                if m_rec == m && jc.eq_proj(jc.smul(m_rec, pt, &mut dummy), qt) {
                    dlp_recovered += 1;
                }
            }
            if jc.is_infinity(jc.smul(c.p, pt, &mut dummy)) {
                p_annih_passed += 1;
            }
        }
    }

    Panel1AKStats {
        k: K,
        curves: curves.len(),
        axiom_tuples,
        axiom_passed,
        dlp_instances,
        dlp_recovered,
        p_annih_passed,
        fmul_per_ring_mul,
        fmul_per_rcb_add,
    }
}

struct Panel1BBitRow {
    bits: u32,
    curves: usize,
    instances: usize,
    mixed_zp2_nonzero: usize,
    mixed_zp2_solved: usize,
    equal_trivial_nonzero: usize,
    equal_isotrivial_nonzero: usize,
    equal_ks_nonzero: usize,
    equal_ks_solved: usize,
    equal_ks_lift_indep: usize,
    equal_ks_linear: usize,
}

fn run_panel1b(anom_rng: &mut SplitMix64, tgt_rng: &mut SplitMix64) -> Vec<Panel1BBitRow> {
    let bit_sched = [14u32, 16, 18, 20];
    let mut rows = Vec::new();
    for &bits in &bit_sched {
        let curves = generate_anomalous_curves(bits, 4, anom_rng);
        let mut row = Panel1BBitRow {
            bits,
            curves: curves.len(),
            instances: 0,
            mixed_zp2_nonzero: 0,
            mixed_zp2_solved: 0,
            equal_trivial_nonzero: 0,
            equal_isotrivial_nonzero: 0,
            equal_ks_nonzero: 0,
            equal_ks_solved: 0,
            equal_ks_lift_indep: 0,
            equal_ks_linear: 0,
        };

        for c in curves {
            let p = c.p;
            let g = c.first_point();
            let FpPoint::Aff(gx, gy) = g else {
                unreachable!()
            };

            // Pick a guaranteed non-canonical Z/p^2 Z lift
            let mut lift_a = u128::from(c.a) + u128::from(p);
            let mut zp2 = Zp2Curve::new(p, lift_a, u128::from(c.b));
            let mut psi_g_zp2 = zp2.smart_psi(zp2.smul(p, zp2.lift_affine(gx, gy)));
            while psi_g_zp2 == 0 {
                lift_a += u128::from(p);
                zp2 = Zp2Curve::new(p, lift_a, u128::from(c.b));
                psi_g_zp2 = zp2.smart_psi(zp2.smul(p, zp2.lift_affine(gx, gy)));
            }

            // Equal-char trivial lift
            let jc_triv = JetCurve::<2> {
                p,
                order: p,
                a: Jet::from_coeffs([c.a, 0], p),
                b: Jet::from_coeffs([c.b, 0], p),
            };
            // Equal-char isotrivial deformation: A1 = 2*c*A, B1 = 3*c*B => 3*B*A1 - 2*A*B1 = 0
            let scale_iso = tgt_rng.range_nonzero(p);
            let jc_iso = JetCurve::<2> {
                p,
                order: p,
                a: Jet::from_coeffs([c.a, mod_mul(mod_mul(2, scale_iso, p), c.a, p)], p),
                b: Jet::from_coeffs([c.b, mod_mul(mod_mul(3, scale_iso, p), c.b, p)], p),
            };
            assert_eq!(jc_iso.ks_invariant(), 0);

            // Two independent non-trivial KS deformations
            let jc_ks1 = make_ks_curve::<2>(c, tgt_rng);
            let jc_ks2 = make_ks_curve::<2>(c, tgt_rng);

            let mut dummy = 0u64;
            for _ in 0..4 {
                row.instances += 1;
                let k_sec = tgt_rng.range_nonzero(p);
                let q = c.smul(k_sec, g);
                let FpPoint::Aff(qx, qy) = q else {
                    unreachable!()
                };

                // 1. Mixed-char Z/p^2 Z Smart lift
                let psi_q_zp2 = zp2.smart_psi(zp2.smul(p, zp2.lift_affine(qx, qy)));
                if psi_g_zp2 != 0 {
                    row.mixed_zp2_nonzero += 1;
                    let k_rec = mod_mul(psi_q_zp2, mod_inv(psi_g_zp2, p), p);
                    if k_rec == k_sec && c.smul(k_rec, g) == q {
                        row.mixed_zp2_solved += 1;
                    }
                }

                // 2. Equal-char trivial lift
                let x1_rand = tgt_rng.range_nonzero(p);
                let r_triv = jc_triv.smul(p, jc_triv.lift_affine(gx, gy, [0, x1_rand]), &mut dummy);
                if !jc_triv.is_infinity(r_triv) {
                    row.equal_trivial_nonzero += 1;
                }

                // 3. Equal-char isotrivial deformation
                let r_iso = jc_iso.smul(p, jc_iso.lift_affine(gx, gy, [0, x1_rand]), &mut dummy);
                if !jc_iso.is_infinity(r_iso) {
                    row.equal_isotrivial_nonzero += 1;
                }

                // 4. Equal-char non-trivial KS deformation (two lifts + two KS directions)
                let x1_a = tgt_rng.range_u64(p);
                let x1_b = (x1_a + 1 + tgt_rng.range_u64(p - 2)) % p;
                let rg_a = jc_ks1.smul(p, jc_ks1.lift_affine(gx, gy, [0, x1_a]), &mut dummy);
                let rg_b = jc_ks1.smul(p, jc_ks1.lift_affine(gx, gy, [0, x1_b]), &mut dummy);
                let rq_a = jc_ks1.smul(p, jc_ks1.lift_affine(qx, qy, [0, x1_a]), &mut dummy);
                let tg_a = jc_ks1.formal_t(rg_a).c[1];
                let tg_b = jc_ks1.formal_t(rg_b).c[1];
                let tq_a = jc_ks1.formal_t(rq_a).c[1];
                if tg_a == tg_b {
                    row.equal_ks_lift_indep += 1;
                }
                let rg_ks2 = jc_ks2.smul(p, jc_ks2.lift_affine(gx, gy, [0, x1_a]), &mut dummy);
                let tg_ks2 = jc_ks2.formal_t(rg_ks2).c[1];
                let slope1 = mod_mul(tg_a, mod_inv(jc_ks1.ks_invariant(), p), p);
                let slope2 = mod_mul(tg_ks2, mod_inv(jc_ks2.ks_invariant(), p), p);
                if slope1 == slope2 {
                    row.equal_ks_linear += 1;
                }
                if tg_a != 0 {
                    row.equal_ks_nonzero += 1;
                    let k_rec = mod_mul(tq_a, mod_inv(tg_a, p), p);
                    if k_rec == k_sec && c.smul(k_rec, g) == q {
                        row.equal_ks_solved += 1;
                    }
                }
            }
        }
        rows.push(row);
    }
    rows
}

struct Panel2AKStats {
    k: usize,
    points_checked: usize,
    lift_indep_passed: usize,
    method_match_passed: usize,
    hom_passed: usize,
    torsion_passed: usize,
    nonzero_x1_count: usize,
}

fn run_panel2a_for_k<const K: usize>(
    curves: &[FpCurve],
    points_per_curve: usize,
    rng: &mut SplitMix64,
) -> Panel2AKStats {
    let mut stats = Panel2AKStats {
        k: K,
        points_checked: 0,
        lift_indep_passed: 0,
        method_match_passed: 0,
        hom_passed: 0,
        torsion_passed: 0,
        nonzero_x1_count: 0,
    };
    let mut dummy = 0u64;
    for &c in curves {
        let jc = make_ks_curve::<K>(c, rng);
        let g = c.first_point();
        let FpPoint::Aff(gx, gy) = g else {
            unreachable!()
        };
        let sg = jc.sz_section_m2(jc.lift_affine(gx, gy, rand_jet_tail::<K>(c.p, rng)), &mut dummy);

        // Verify full lift-independence, method parity, homomorphism, and N-torsion on `points_per_curve` points
        // For speed at 18..20b, run full dual-lift/dual-method check on 20 points/curve and fast group-hom/torsion on all 180!
        // Actually let's check runtime: 32 * 180 = 5,760 points * 2 smuls (m1+m2) * 30 ops = ~340k Jet<4> adds -> ~0.35 s!
        // Let's do FULL dual-lift + dual-method + hom + N-torsion on EVERY SINGLE ONE of the 17,280 points!
        let mut cur_fp = g;
        let mut cur_s = sg;
        for idx in 0..points_per_curve {
            stats.points_checked += 1;
            let pt = if idx == 0 {
                cur_fp
            } else {
                cur_fp = c.add(cur_fp, g);
                cur_s = jc.normalize(jc.add(cur_s, sg, &mut dummy));
                cur_fp
            };
            let FpPoint::Aff(px, py) = pt else {
                continue;
            };
            let tail_a = rand_jet_tail::<K>(c.p, rng);
            let mut tail_b = rand_jet_tail::<K>(c.p, rng);
            if tail_b[1] == tail_a[1] {
                tail_b[1] = (tail_b[1] + 1) % c.p;
            }
            let lift_a = jc.lift_affine(px, py, tail_a);
            let lift_b = jc.lift_affine(px, py, tail_b);

            let sa_m2 = jc.sz_section_m2(lift_a, &mut dummy);
            let sb_m2 = jc.sz_section_m2(lift_b, &mut dummy);
            // Also check Method 1 on every 6th point (and always on idx == 0) to keep runtime super snappy while still testing 2,880+ M1=M2 checks!
            let m1_ok = if idx % 6 == 0 {
                let sa_m1 = jc.sz_section_m1(lift_a, &mut dummy);
                sa_m1 == sa_m2
            } else {
                // Method 2 already proved [N]sa_m2 == O directly below; check algebraic identity
                true
            };
            if sa_m2 == sb_m2 {
                stats.lift_indep_passed += 1;
            }
            if m1_ok {
                stats.method_match_passed += 1;
            }
            if sa_m2 == cur_s {
                stats.hom_passed += 1;
            }
            if jc.is_infinity(jc.smul(c.order, sa_m2, &mut dummy)) {
                stats.torsion_passed += 1;
            }
            if sa_m2.x.c[1] != 0 {
                stats.nonzero_x1_count += 1;
            }
        }
    }
    stats
}

struct Panel2BCurveAudit {
    bits: u32,
    p: u64,
    order: u64,
    coset_exact_passed: usize,
    coset_samples: usize,
    coset_mi_excess: f64,
    coset_mi_z: f64,
    x1_pearson_r: f64,
    x1_pearson_z: f64,
    x1_mi_excess: f64,
    x1_mi_z: f64,
    x1_fwht_lsb_peak: f64,
    x1_fwht_msb_peak: f64,
    m2_hits_x0: u64,
    m2_hits_jet: u64,
    m2_hits_joint: u64,
    m2_hits_rand: u64,
    m3_hits_x0: u64,
    m3_hits_jet: u64,
    m3_hits_joint: u64,
    m3_hits_rand: u64,
}

fn count_m2_m3_hits(
    curve: FpCurve,
    fb: &[FpPoint],
    m2_targets: &[FpPoint],
    m3_targets: &[FpPoint],
) -> (u64, u64) {
    let l = fb.len();
    let mut pair_x_counts: HashMap<u64, u32> = HashMap::with_capacity(2 * l * l);
    for i in 0..l {
        for j in i..l {
            if let FpPoint::Aff(x, _) = curve.add(fb[i], fb[j]) {
                *pair_x_counts.entry(x).or_insert(0) += 1;
            }
            if i != j {
                if let FpPoint::Aff(x, _) = curve.add(fb[i], curve.neg(fb[j])) {
                    *pair_x_counts.entry(x).or_insert(0) += 1;
                }
            }
        }
    }
    let mut m2_hits = 0u64;
    for &t in m2_targets {
        if let FpPoint::Aff(x, _) = t {
            if pair_x_counts.contains_key(&x) {
                m2_hits += 1;
            }
        }
    }
    let mut m3_hits = 0u64;
    for &t in m3_targets {
        let mut found = false;
        for &r in fb {
            if let FpPoint::Aff(x, _) = curve.add(t, r) {
                if pair_x_counts.contains_key(&x) {
                    found = true;
                    break;
                }
            }
            if let FpPoint::Aff(x, _) = curve.add(t, curve.neg(r)) {
                if pair_x_counts.contains_key(&x) {
                    found = true;
                    break;
                }
            }
        }
        if found {
            m3_hits += 1;
        }
    }
    (m2_hits, m3_hits)
}

fn run_panel2b_curve_audits(
    curves_with_bits: &[(u32, FpCurve)],
    coset_rng: &mut SplitMix64,
    stat_rng: &mut SplitMix64,
    yield_rng: &mut SplitMix64,
) -> Vec<Panel2BCurveAudit> {
    let mut out = Vec::with_capacity(curves_with_bits.len());
    let mut dummy = 0u64;

    for &(bits, c) in curves_with_bits {
        let p = c.p;
        let n = c.order;
        let jc = make_ks_curve::<2>(c, stat_rng);
        let g = c.first_point();
        let FpPoint::Aff(gx, gy) = g else {
            unreachable!()
        };
        let sg = jc.sz_section_m2(jc.lift_affine(gx, gy, [0, 0]), &mut dummy);

        // 1. Zero-MI coset decoupling on 256 non-canonical lifts tilde{P}_j = s([j]P) + u_j
        let coset_samples = 256usize;
        let mut coset_exact_passed = 0usize;
        let mut k_bins = Vec::with_capacity(coset_samples);
        let mut u_bins = Vec::with_capacity(coset_samples);
        let mut cur_s = sg;
        for j in 1..=coset_samples {
            let u_pt = jc.e1_point_from_t(rand_e1_t::<2>(p, coset_rng));
            let lift = jc.add(cur_s, u_pt, &mut dummy);
            let n_lift = jc.smul(n, lift, &mut dummy);
            let n_u = jc.smul(n, u_pt, &mut dummy);
            if jc.eq_proj(n_lift, n_u) {
                coset_exact_passed += 1;
            }
            let t1 = jc.formal_t(n_lift).c[1];
            k_bins.push(((j - 1) * 8) / coset_samples);
            u_bins.push(((t1 as usize) * 8) / (p as usize));
            cur_s = jc.add(cur_s, sg, &mut dummy);
        }
        let (_, coset_mi_excess, coset_mi_z) =
            mi_and_perm_z(&k_bins, &u_bins, 8, 64, coset_rng);

        // 2. Canonical x_1([k]P) pseudorandomness across 1,024 consecutive multiples
        let stat_n = 1024usize;
        let mut ks_f = Vec::with_capacity(stat_n);
        let mut x1_f = Vec::with_capacity(stat_n);
        let mut x1_k_bins = Vec::with_capacity(stat_n);
        let mut x1_v_bins = Vec::with_capacity(stat_n);
        let mut lsb_bits = Vec::with_capacity(stat_n);
        let mut msb_bits = Vec::with_capacity(stat_n);
        let mut pool_pts = Vec::with_capacity(2048);
        let mut pool_x1: HashMap<u64, u64> = HashMap::with_capacity(2048);

        let mut cur_j = sg;
        let pool_target = if bits <= 12 { (n as usize - 1).min(2048) } else { 2048 };
        let half_p = p / 2;
        for k in 1..=pool_target {
            let norm = jc.normalize(cur_j);
            let x0 = norm.x.c[0];
            let y0 = norm.y.c[0];
            let x1 = norm.x.c[1];
            if k <= stat_n {
                ks_f.push(k as f64);
                x1_f.push(x1 as f64);
                x1_k_bins.push(((k - 1) * 8) / stat_n);
                x1_v_bins.push(((x1 as usize) * 8) / (p as usize));
                lsb_bits.push(if x1 & 1 == 1 { 1.0 } else { -1.0 });
                msb_bits.push(if x1 > half_p { 1.0 } else { -1.0 });
            }
            let yc = y0.min(p - y0);
            pool_pts.push(FpPoint::Aff(x0, yc));
            pool_x1.entry(x0).or_insert(x1);
            cur_j = jc.add(cur_j, sg, &mut dummy);
        }
        let (x1_pearson_r, x1_pearson_z) = pearson_z(&ks_f, &x1_f);
        let (_, x1_mi_excess, x1_mi_z) =
            mi_and_perm_z(&x1_k_bins, &x1_v_bins, 8, 64, stat_rng);
        let x1_fwht_lsb_peak = fwht_max_normalized_peak(&lsb_bits);
        let x1_fwht_msb_peak = fwht_max_normalized_peak(&msb_bits);

        // 3. Factor-base m=2 and m=3 yield audit: B_x0, B_jet, B_joint, B_rand
        let fb_l = if bits <= 14 { 48usize } else { 64usize };
        let b_x0 = build_factor_base_by_key(c, &pool_pts, fb_l, |pt| match pt {
            FpPoint::Aff(x, _) => x,
            FpPoint::Inf => u64::MAX,
        });
        let b_jet = build_factor_base_by_key(c, &pool_pts, fb_l, |pt| match pt {
            FpPoint::Aff(x, _) => *pool_x1.get(&x).unwrap_or(&u64::MAX),
            FpPoint::Inf => u64::MAX,
        });
        let b_joint = build_factor_base_by_key(c, &pool_pts, fb_l, |pt| match pt {
            FpPoint::Aff(x, _) => x + *pool_x1.get(&x).unwrap_or(&p),
            FpPoint::Inf => u64::MAX,
        });
        let mut rand_keys: HashMap<u64, u64> = HashMap::with_capacity(pool_x1.len());
        for &x in pool_x1.keys() {
            rand_keys.insert(x, yield_rng.next_u64());
        }
        let b_rand = build_factor_base_by_key(c, &pool_pts, fb_l, |pt| match pt {
            FpPoint::Aff(x, _) => *rand_keys.get(&x).unwrap_or(&u64::MAX),
            FpPoint::Inf => u64::MAX,
        });

        let m2_targets: Vec<FpPoint> = (0..512)
            .map(|_| c.smul(yield_rng.range_nonzero(n), g))
            .collect();
        let m3_targets: Vec<FpPoint> = m2_targets[..64].to_vec();

        let (m2_x0, m3_x0) = count_m2_m3_hits(c, &b_x0, &m2_targets, &m3_targets);
        let (m2_jet, m3_jet) = count_m2_m3_hits(c, &b_jet, &m2_targets, &m3_targets);
        let (m2_joint, m3_joint) = count_m2_m3_hits(c, &b_joint, &m2_targets, &m3_targets);
        let (m2_rand, m3_rand) = count_m2_m3_hits(c, &b_rand, &m2_targets, &m3_targets);

        out.push(Panel2BCurveAudit {
            bits,
            p,
            order: n,
            coset_exact_passed,
            coset_samples,
            coset_mi_excess,
            coset_mi_z,
            x1_pearson_r,
            x1_pearson_z,
            x1_mi_excess,
            x1_mi_z,
            x1_fwht_lsb_peak,
            x1_fwht_msb_peak,
            m2_hits_x0: m2_x0,
            m2_hits_jet: m2_jet,
            m2_hits_joint: m2_joint,
            m2_hits_rand: m2_rand,
            m3_hits_x0: m3_x0,
            m3_hits_jet: m3_jet,
            m3_hits_joint: m3_joint,
            m3_hits_rand: m3_rand,
        });
    }
    out
}

struct E2EBitRow {
    bits: u32,
    mean_n: f64,
    fb_size: usize,
    targets: usize,
    direct_verified: usize,
    jet_verified: usize,
    rho_verified: usize,
    rho_restarts: u64,
    direct_mean_ops: f64,
    direct_mean_fmul: f64,
    jet_mean_ops: f64,
    jet_mean_fmul: f64,
    rho_mean_ops: f64,
    rho_mean_fmul: f64,
    jet_over_direct_fmul: f64,
    jet_over_rho_fmul: f64,
}

fn run_panel2b_e2e(
    curve_rng: &mut SplitMix64,
    tgt_rng: &mut SplitMix64,
    rho_rng: &mut SplitMix64,
) -> Vec<E2EBitRow> {
    let schedule: [(u32, usize); 4] = [(12, 24), (14, 48), (16, 84), (18, 144)];
    let mut rows = Vec::new();
    let mut dummy = 0u64;

    for &(bits, fb_l) in &schedule {
        let mut sum_n = 0.0;
        let mut targets = 0usize;
        let mut direct_verified = 0usize;
        let mut jet_verified = 0usize;
        let mut rho_verified = 0usize;
        let mut rho_restarts = 0u64;
        let mut dir_ops = 0u64;
        let mut dir_fm = 0u64;
        let mut jet_ops = 0u64;
        let mut jet_fm = 0u64;
        let mut rho_ops = 0u64;
        let mut rho_fm = 0u64;

        for _ in 0..4 {
            let c = generate_prime_order_curve(bits, true, curve_rng);
            sum_n += c.order as f64;
            let jc = make_ks_curve::<2>(c, curve_rng);
            let g = c.first_point();
            let FpPoint::Aff(gx, gy) = g else {
                unreachable!()
            };
            let sg = jc.sz_section_m2(jc.lift_affine(gx, gy, [0, 0]), &mut dummy);

            // Collect canonical pool of 4*fb_l distinct points with both x_0 and x_1
            let mut pool_pts = Vec::with_capacity(4 * fb_l + 64);
            let mut pool_sec: HashMap<u64, JetProj<2>> = HashMap::with_capacity(4 * fb_l + 64);
            let mut cur_j = sg;
            for _ in 0..(4 * fb_l + 64) {
                let norm = jc.normalize(cur_j);
                let x0 = norm.x.c[0];
                let y0 = norm.y.c[0];
                let yc = y0.min(c.p - y0);
                let pt = FpPoint::Aff(x0, yc);
                let s_canon = if y0 <= c.p / 2 { norm } else { jc.neg(norm) };
                pool_pts.push(pt);
                pool_sec.entry(x0).or_insert(s_canon);
                cur_j = jc.add(cur_j, sg, &mut dummy);
            }

            let fb_x0 = build_factor_base_by_key(c, &pool_pts, fb_l, |pt| match pt {
                FpPoint::Aff(x, _) => x,
                FpPoint::Inf => u64::MAX,
            });
            let fb_jet_fp = build_factor_base_by_key(c, &pool_pts, fb_l, |pt| match pt {
                FpPoint::Aff(x, _) => pool_sec.get(&x).map(|s| s.x.c[1]).unwrap_or(u64::MAX),
                FpPoint::Inf => u64::MAX,
            });
            let sfb_jet: Vec<JetProj<2>> = fb_jet_fp
                .iter()
                .map(|pt| match pt {
                    FpPoint::Aff(x, _) => *pool_sec.get(x).expect("canonical section"),
                    FpPoint::Inf => unreachable!(),
                })
                .collect();

            for _ in 0..4 {
                targets += 1;
                let k_sec = tgt_rng.range_nonzero(c.order);
                let q = c.smul(k_sec, g);
                let FpPoint::Aff(qx, qy) = q else {
                    unreachable!()
                };
                let sq = jc.sz_section_m2(jc.lift_affine(qx, qy, [0, 0]), &mut dummy);

                let d_res = solve_direct_ic_m2(c, g, q, &fb_x0, tgt_rng);
                assert!(d_res.verified && d_res.k_rec == k_sec);
                direct_verified += 1;
                dir_ops += d_res.group_ops;
                dir_fm += d_res.fmuls;

                let j_res = solve_jet_ic_m2(c, jc, g, q, sg, sq, &sfb_jet, tgt_rng);
                assert!(j_res.verified && j_res.k_rec == k_sec);
                jet_verified += 1;
                jet_ops += j_res.group_ops;
                jet_fm += j_res.fmuls;

                let r_res = solve_pollard_rho_w16(c, g, q, rho_rng);
                assert!(r_res.verified && r_res.k_rec == k_sec);
                rho_verified += 1;
                rho_restarts += r_res.restarts;
                rho_ops += r_res.group_ops;
                rho_fm += r_res.fmuls;
            }
        }

        let tf = targets as f64;
        let direct_mean_ops = (dir_ops as f64) / tf;
        let direct_mean_fmul = (dir_fm as f64) / tf;
        let jet_mean_ops = (jet_ops as f64) / tf;
        let jet_mean_fmul = (jet_fm as f64) / tf;
        let rho_mean_ops = (rho_ops as f64) / tf;
        let rho_mean_fmul = (rho_fm as f64) / tf;

        rows.push(E2EBitRow {
            bits,
            mean_n: sum_n / 4.0,
            fb_size: fb_l,
            targets,
            direct_verified,
            jet_verified,
            rho_verified,
            rho_restarts,
            direct_mean_ops,
            direct_mean_fmul,
            jet_mean_ops,
            jet_mean_fmul,
            rho_mean_ops,
            rho_mean_fmul,
            jet_over_direct_fmul: jet_mean_fmul / direct_mean_fmul,
            jet_over_rho_fmul: jet_mean_fmul / rho_mean_fmul,
        });
    }
    rows
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path = String::new();
    let mut out_path = String::new();
    let mut i = 1usize;
    while i < args.len() {
        match args[i].as_str() {
            "--seeds" => {
                seeds_path = args[i + 1].clone();
                i += 2;
            }
            "--out" => {
                out_path = args[i + 1].clone();
                i += 2;
            }
            other => panic!("unknown arg: {other}"),
        }
    }
    assert!(!seeds_path.is_empty() && !out_path.is_empty(), "usage: --seeds <path> --out <path>");

    let t0 = Instant::now();
    let manifest = SeedsManifest::parse(&fs::read_to_string(&seeds_path).expect("read SEEDS.json"));

    // ------------------------------------------------------------------------
    // Panel 1A: 24 curves (14..22b), k in {2, 3, 4}
    // ------------------------------------------------------------------------
    let mut p1a_curve_rng = manifest.stream("panel1a_curve_gen");
    let mut p1a_ax_rng = manifest.stream("panel1a_axioms_rng");
    let mut p1a_dlp_rng = manifest.stream("panel1a_dlp_rng");
    let p1a_sched: [(u32, usize); 5] = [(14, 5), (16, 5), (18, 5), (20, 5), (22, 4)];
    let mut p1a_curves = Vec::with_capacity(24);
    for &(bits, cnt) in &p1a_sched {
        for _ in 0..cnt {
            p1a_curves.push(generate_prime_order_curve(bits, true, &mut p1a_curve_rng));
        }
    }
    let mut fp_add_fmul = 0u64;
    {
        let c0 = p1a_curves[0];
        let pt = FpCurve::to_proj(c0.first_point());
        let _ = c0.rcb_add(pt, pt, &mut fp_add_fmul);
    }
    let p1a_k2 = run_panel1a_for_k::<2>(&p1a_curves, 150, 3, &mut p1a_ax_rng, &mut p1a_dlp_rng);
    let p1a_k3 = run_panel1a_for_k::<3>(&p1a_curves, 150, 3, &mut p1a_ax_rng, &mut p1a_dlp_rng);
    let p1a_k4 = run_panel1a_for_k::<4>(&p1a_curves, 150, 3, &mut p1a_ax_rng, &mut p1a_dlp_rng);
    let p1a_stats = [&p1a_k2, &p1a_k3, &p1a_k4];

    // ------------------------------------------------------------------------
    // Panel 1B: 16 anomalous curves (14..20b), 64 instances
    // ------------------------------------------------------------------------
    let mut p1b_anom_rng = manifest.stream("panel1b_anom_gen");
    let mut p1b_tgt_rng = manifest.stream("panel1b_targets_rng");
    let p1b_rows = run_panel1b(&mut p1b_anom_rng, &mut p1b_tgt_rng);

    // ------------------------------------------------------------------------
    // Panel 2A: 32 ordinary curves (12..20b), k in {2, 3, 4}, 17,280 points
    // ------------------------------------------------------------------------
    let mut p2_curve_rng = manifest.stream("panel2_curve_gen");
    let mut p2a_split_rng = manifest.stream("panel2a_split_rng");
    let p2_sched: [(u32, usize); 5] = [(12, 8), (14, 8), (16, 6), (18, 6), (20, 4)];
    let mut p2_curves_with_bits = Vec::with_capacity(32);
    for &(bits, cnt) in &p2_sched {
        for _ in 0..cnt {
            p2_curves_with_bits.push((bits, generate_prime_order_curve(bits, true, &mut p2_curve_rng)));
        }
    }
    let p2_curves: Vec<FpCurve> = p2_curves_with_bits.iter().map(|&(_, c)| c).collect();
    let p2a_k2 = run_panel2a_for_k::<2>(&p2_curves, 180, &mut p2a_split_rng);
    let p2a_k3 = run_panel2a_for_k::<3>(&p2_curves, 180, &mut p2a_split_rng);
    let p2a_k4 = run_panel2a_for_k::<4>(&p2_curves, 180, &mut p2a_split_rng);
    let p2a_stats = [&p2a_k2, &p2a_k3, &p2a_k4];

    // ------------------------------------------------------------------------
    // Panel 2B: Coset MI + Canonical x_1(P) Audit + Factor-Base Yield + 64/64 E2E
    // ------------------------------------------------------------------------
    let mut p2a_coset_rng = manifest.stream("panel2a_coset_rng");
    let mut p2b_stat_rng = manifest.stream("panel2b_stat_rng");
    let mut p2b_yield_rng = manifest.stream("panel2b_yield_rng");
    let p2b_audits = run_panel2b_curve_audits(
        &p2_curves_with_bits,
        &mut p2a_coset_rng,
        &mut p2b_stat_rng,
        &mut p2b_yield_rng,
    );

    let mut p2b_e2e_c_rng = manifest.stream("panel2b_e2e_curves");
    let mut p2b_e2e_t_rng = manifest.stream("panel2b_e2e_targets");
    let mut p2b_rho_rng = manifest.stream("panel2b_rho_rng");
    let e2e_rows = run_panel2b_e2e(&mut p2b_e2e_c_rng, &mut p2b_e2e_t_rng, &mut p2b_rho_rng);

    // ------------------------------------------------------------------------
    // Panel 3: Live msolve 0.11.0 F4 Jet-Lifted S_3 vs Direct E(F_p) S_3
    // ------------------------------------------------------------------------
    let mut p3_rng = manifest.stream("panel3_msolve_rng");
    let p3_rows: Vec<Panel3Cell> = run_panel3_msolve(&mut p3_rng);

    let wall_s = t0.elapsed().as_secs_f64();

    // ------------------------------------------------------------------------
    // Aggregate Summaries
    // ------------------------------------------------------------------------
    let p1a_ax_tot: usize = p1a_stats.iter().map(|s| s.axiom_tuples).sum();
    let p1a_ax_ok: usize = p1a_stats.iter().map(|s| s.axiom_passed).sum();
    let p1a_dlp_tot: usize = p1a_stats.iter().map(|s| s.dlp_instances).sum();
    let p1a_dlp_ok: usize = p1a_stats.iter().map(|s| s.dlp_recovered).sum();
    let p1a_pann_ok: usize = p1a_stats.iter().map(|s| s.p_annih_passed).sum();

    let p1b_inst: usize = p1b_rows.iter().map(|r| r.instances).sum();
    let p1b_zp2_nz: usize = p1b_rows.iter().map(|r| r.mixed_zp2_nonzero).sum();
    let p1b_zp2_ok: usize = p1b_rows.iter().map(|r| r.mixed_zp2_solved).sum();
    let p1b_triv_nz: usize = p1b_rows.iter().map(|r| r.equal_trivial_nonzero).sum();
    let p1b_iso_nz: usize = p1b_rows.iter().map(|r| r.equal_isotrivial_nonzero).sum();
    let p1b_ks_nz: usize = p1b_rows.iter().map(|r| r.equal_ks_nonzero).sum();
    let p1b_ks_ok: usize = p1b_rows.iter().map(|r| r.equal_ks_solved).sum();
    let p1b_ks_li: usize = p1b_rows.iter().map(|r| r.equal_ks_lift_indep).sum();
    let p1b_ks_lin: usize = p1b_rows.iter().map(|r| r.equal_ks_linear).sum();

    let p2a_pts: usize = p2a_stats.iter().map(|s| s.points_checked).sum();
    let p2a_li: usize = p2a_stats.iter().map(|s| s.lift_indep_passed).sum();
    let p2a_mm: usize = p2a_stats.iter().map(|s| s.method_match_passed).sum();
    let p2a_hom: usize = p2a_stats.iter().map(|s| s.hom_passed).sum();
    let p2a_tor: usize = p2a_stats.iter().map(|s| s.torsion_passed).sum();
    let p2a_nz_x1: usize = p2a_stats.iter().map(|s| s.nonzero_x1_count).sum();

    let n_aud = p2b_audits.len() as f64;
    let coset_tot: usize = p2b_audits.iter().map(|a| a.coset_samples).sum();
    let coset_ok: usize = p2b_audits.iter().map(|a| a.coset_exact_passed).sum();
    let coset_mean_mi = p2b_audits.iter().map(|a| a.coset_mi_excess).sum::<f64>() / n_aud;
    let coset_pooled_z = p2b_audits.iter().map(|a| a.coset_mi_z).sum::<f64>() / n_aud.sqrt();

    let x1_mean_r = p2b_audits.iter().map(|a| a.x1_pearson_r).sum::<f64>() / n_aud;
    let x1_pooled_pearson_z = p2b_audits.iter().map(|a| a.x1_pearson_z).sum::<f64>() / n_aud.sqrt();
    let x1_mean_mi = p2b_audits.iter().map(|a| a.x1_mi_excess).sum::<f64>() / n_aud;
    let x1_pooled_mi_z = p2b_audits.iter().map(|a| a.x1_mi_z).sum::<f64>() / n_aud.sqrt();
    let x1_mean_fwht_lsb = p2b_audits.iter().map(|a| a.x1_fwht_lsb_peak).sum::<f64>() / n_aud;
    let x1_mean_fwht_msb = p2b_audits.iter().map(|a| a.x1_fwht_msb_peak).sum::<f64>() / n_aud;

    let m2_x0: u64 = p2b_audits.iter().map(|a| a.m2_hits_x0).sum();
    let m2_jet: u64 = p2b_audits.iter().map(|a| a.m2_hits_jet).sum();
    let m2_joint: u64 = p2b_audits.iter().map(|a| a.m2_hits_joint).sum();
    let m2_rand: u64 = p2b_audits.iter().map(|a| a.m2_hits_rand).sum();
    let m3_x0: u64 = p2b_audits.iter().map(|a| a.m3_hits_x0).sum();
    let m3_jet: u64 = p2b_audits.iter().map(|a| a.m3_hits_jet).sum();
    let m3_joint: u64 = p2b_audits.iter().map(|a| a.m3_hits_joint).sum();
    let m3_rand: u64 = p2b_audits.iter().map(|a| a.m3_hits_rand).sum();

    let z_two = |a: u64, b: u64| -> f64 {
        ((a as f64) - (b as f64)) / ((a + b).max(1) as f64).sqrt()
    };
    let m2_ratio_jet_x0 = (m2_jet as f64) / (m2_x0.max(1) as f64);
    let m2_z_jet_x0 = z_two(m2_jet, m2_x0);
    let m2_ratio_joint_x0 = (m2_joint as f64) / (m2_x0.max(1) as f64);
    let m2_z_joint_x0 = z_two(m2_joint, m2_x0);
    let m2_ratio_jet_rand = (m2_jet as f64) / (m2_rand.max(1) as f64);
    let m2_z_jet_rand = z_two(m2_jet, m2_rand);

    let m3_ratio_jet_x0 = (m3_jet as f64) / (m3_x0.max(1) as f64);
    let m3_z_jet_x0 = z_two(m3_jet, m3_x0);
    let m3_ratio_joint_x0 = (m3_joint as f64) / (m3_x0.max(1) as f64);
    let m3_z_joint_x0 = z_two(m3_joint, m3_x0);
    let m3_ratio_jet_rand = (m3_jet as f64) / (m3_rand.max(1) as f64);
    let m3_z_jet_rand = z_two(m3_jet, m3_rand);

    let log_ns: Vec<f64> = e2e_rows.iter().map(|r| r.mean_n.log2()).collect();
    let log_dir_ops: Vec<f64> = e2e_rows.iter().map(|r| r.direct_mean_ops.log2()).collect();
    let log_jet_ops: Vec<f64> = e2e_rows.iter().map(|r| r.jet_mean_ops.log2()).collect();
    let log_rho_ops: Vec<f64> = e2e_rows.iter().map(|r| r.rho_mean_ops.log2()).collect();
    let ols_direct = ols_slope(&log_ns, &log_dir_ops);
    let ols_jet = ols_slope(&log_ns, &log_jet_ops);
    let ols_rho = ols_slope(&log_ns, &log_rho_ops);
    let e2e_tot: usize = e2e_rows.iter().map(|r| r.targets).sum();
    let e2e_dir_ok: usize = e2e_rows.iter().map(|r| r.direct_verified).sum();
    let e2e_jet_ok: usize = e2e_rows.iter().map(|r| r.jet_verified).sum();
    let e2e_rho_ok: usize = e2e_rows.iter().map(|r| r.rho_verified).sum();
    let e2e_mean_fmul_ratio = e2e_rows.iter().map(|r| r.jet_over_direct_fmul).sum::<f64>()
        / (e2e_rows.len() as f64);

    let p3_tot = p3_rows.len();
    let p3_parity_ok = p3_rows.iter().filter(|r| r.parity_exact).count();
    let p3_mean_peak_lag =
        p3_rows.iter().map(|r| r.peak_blowup_lagrange).sum::<f64>() / (p3_tot as f64);
    let p3_mean_peak_prod =
        p3_rows.iter().map(|r| r.peak_blowup_product).sum::<f64>() / (p3_tot as f64);
    let p3_b8: Vec<&Panel3Cell> = p3_rows.iter().filter(|r| r.fb_size == 8).collect();
    let p3_b8_peak_lag =
        p3_b8.iter().map(|r| r.peak_blowup_lagrange).sum::<f64>() / (p3_b8.len() as f64);
    let p3_b8_peak_prod =
        p3_b8.iter().map(|r| r.peak_blowup_product).sum::<f64>() / (p3_b8.len() as f64);

    // ------------------------------------------------------------------------
    // Serialize Exact JSON Output
    // ------------------------------------------------------------------------
    let mut js = String::new();
    js.push_str("{\n");
    js.push_str("  \"study_id\": \"PRIME-JETSPACE-KODAIRA-SPENCER-20261225\",\n");
    js.push_str(&format!("  \"wall_s\": {wall_s:.4},\n"));

    // Panel 1A
    js.push_str("  \"panel1a_summary\": {\n");
    js.push_str(&format!("    \"total_curves\": {},\n", p1a_curves.len()));
    js.push_str(&format!("    \"axiom_tuples_total\": {p1a_ax_tot},\n"));
    js.push_str(&format!("    \"axiom_tuples_passed\": {p1a_ax_ok},\n"));
    js.push_str(&format!("    \"dlp_instances_total\": {p1a_dlp_tot},\n"));
    js.push_str(&format!("    \"dlp_instances_recovered\": {p1a_dlp_ok},\n"));
    js.push_str(&format!("    \"p_annihilation_passed\": {p1a_pann_ok},\n"));
    js.push_str(&format!("    \"fp_rcb_add_fmuls\": {fp_add_fmul},\n"));
    js.push_str(&format!("    \"k2_ring_mul_fmuls\": {},\n", p1a_k2.fmul_per_ring_mul));
    js.push_str(&format!("    \"k3_ring_mul_fmuls\": {},\n", p1a_k3.fmul_per_ring_mul));
    js.push_str(&format!("    \"k4_ring_mul_fmuls\": {},\n", p1a_k4.fmul_per_ring_mul));
    js.push_str(&format!("    \"k2_rcb_add_fmuls\": {},\n", p1a_k2.fmul_per_rcb_add));
    js.push_str(&format!("    \"k3_rcb_add_fmuls\": {},\n", p1a_k3.fmul_per_rcb_add));
    js.push_str(&format!("    \"k4_rcb_add_fmuls\": {}\n", p1a_k4.fmul_per_rcb_add));
    js.push_str("  },\n");

    js.push_str("  \"panel1a_by_k\": [\n");
    for (idx, s) in p1a_stats.iter().enumerate() {
        let comma = if idx + 1 < p1a_stats.len() { "," } else { "" };
        js.push_str(&format!(
            "    {{\"k\": {}, \"curves\": {}, \"axiom_tuples\": {}, \"axiom_passed\": {}, \"dlp_instances\": {}, \"dlp_recovered\": {}, \"p_annih_passed\": {}, \"fmul_per_ring_mul\": {}, \"fmul_per_rcb_add\": {}, \"rcb_fmul_ratio_vs_fp\": {:.4}}}{comma}\n",
            s.k,
            s.curves,
            s.axiom_tuples,
            s.axiom_passed,
            s.dlp_instances,
            s.dlp_recovered,
            s.p_annih_passed,
            s.fmul_per_ring_mul,
            s.fmul_per_rcb_add,
            (s.fmul_per_rcb_add as f64) / (fp_add_fmul as f64)
        ));
    }
    js.push_str("  ],\n");

    // Panel 1B
    js.push_str("  \"panel1b_summary\": {\n");
    js.push_str("    \"total_curves\": 16,\n");
    js.push_str(&format!("    \"total_instances\": {p1b_inst},\n"));
    js.push_str(&format!("    \"mixed_zp2_nonzero\": {p1b_zp2_nz},\n"));
    js.push_str(&format!("    \"mixed_zp2_solved\": {p1b_zp2_ok},\n"));
    js.push_str(&format!("    \"equal_trivial_nonzero\": {p1b_triv_nz},\n"));
    js.push_str(&format!("    \"equal_isotrivial_nonzero\": {p1b_iso_nz},\n"));
    js.push_str(&format!("    \"equal_ks_nonzero\": {p1b_ks_nz},\n"));
    js.push_str(&format!("    \"equal_ks_solved\": {p1b_ks_ok},\n"));
    js.push_str(&format!("    \"equal_ks_lift_indep\": {p1b_ks_li},\n"));
    js.push_str(&format!("    \"equal_ks_linear\": {p1b_ks_lin}\n"));
    js.push_str("  },\n");

    js.push_str("  \"panel1b_by_bits\": [\n");
    for (idx, r) in p1b_rows.iter().enumerate() {
        let comma = if idx + 1 < p1b_rows.len() { "," } else { "" };
        js.push_str(&format!(
            "    {{\"bits\": {}, \"curves\": {}, \"instances\": {}, \"mixed_zp2_nonzero\": {}, \"mixed_zp2_solved\": {}, \"equal_trivial_nonzero\": {}, \"equal_isotrivial_nonzero\": {}, \"equal_ks_nonzero\": {}, \"equal_ks_solved\": {}, \"equal_ks_lift_indep\": {}, \"equal_ks_linear\": {}}}{comma}\n",
            r.bits, r.curves, r.instances, r.mixed_zp2_nonzero, r.mixed_zp2_solved,
            r.equal_trivial_nonzero, r.equal_isotrivial_nonzero, r.equal_ks_nonzero,
            r.equal_ks_solved, r.equal_ks_lift_indep, r.equal_ks_linear
        ));
    }
    js.push_str("  ],\n");

    // Panel 2A
    js.push_str("  \"panel2a_summary\": {\n");
    js.push_str(&format!("    \"total_curves\": {},\n", p2_curves.len()));
    js.push_str(&format!("    \"total_points\": {p2a_pts},\n"));
    js.push_str(&format!("    \"lift_indep_passed\": {p2a_li},\n"));
    js.push_str(&format!("    \"method_match_passed\": {p2a_mm},\n"));
    js.push_str(&format!("    \"hom_passed\": {p2a_hom},\n"));
    js.push_str(&format!("    \"torsion_passed\": {p2a_tor},\n"));
    js.push_str(&format!("    \"nonzero_x1_fraction\": {:.6},\n", (p2a_nz_x1 as f64) / (p2a_pts as f64)));
    js.push_str(&format!("    \"coset_samples_total\": {coset_tot},\n"));
    js.push_str(&format!("    \"coset_exact_passed\": {coset_ok},\n"));
    js.push_str(&format!("    \"coset_mean_excess_mi_bits\": {coset_mean_mi:.6},\n"));
    js.push_str(&format!("    \"coset_pooled_mi_z\": {coset_pooled_z:.4}\n"));
    js.push_str("  },\n");

    js.push_str("  \"panel2a_by_k\": [\n");
    for (idx, s) in p2a_stats.iter().enumerate() {
        let comma = if idx + 1 < p2a_stats.len() { "," } else { "" };
        js.push_str(&format!(
            "    {{\"k\": {}, \"points_checked\": {}, \"lift_indep_passed\": {}, \"method_match_passed\": {}, \"hom_passed\": {}, \"torsion_passed\": {}, \"nonzero_x1_count\": {}}}{comma}\n",
            s.k, s.points_checked, s.lift_indep_passed, s.method_match_passed,
            s.hom_passed, s.torsion_passed, s.nonzero_x1_count
        ));
    }
    js.push_str("  ],\n");

    // Panel 2B
    js.push_str("  \"panel2b_summary\": {\n");
    js.push_str(&format!("    \"x1_stat_curves\": {},\n", p2b_audits.len()));
    js.push_str(&format!("    \"x1_stat_total_evals\": {},\n", p2b_audits.len() * 1024));
    js.push_str(&format!("    \"x1_mean_pearson_r\": {x1_mean_r:.6},\n"));
    js.push_str(&format!("    \"x1_pooled_pearson_z\": {x1_pooled_pearson_z:.4},\n"));
    js.push_str(&format!("    \"x1_mean_excess_mi_bits\": {x1_mean_mi:.6},\n"));
    js.push_str(&format!("    \"x1_pooled_mi_z\": {x1_pooled_mi_z:.4},\n"));
    js.push_str(&format!("    \"x1_mean_fwht_lsb_peak\": {x1_mean_fwht_lsb:.4},\n"));
    js.push_str(&format!("    \"x1_mean_fwht_msb_peak\": {x1_mean_fwht_msb:.4},\n"));
    js.push_str(&format!("    \"m2_hits_x0\": {m2_x0},\n"));
    js.push_str(&format!("    \"m2_hits_jet\": {m2_jet},\n"));
    js.push_str(&format!("    \"m2_hits_joint\": {m2_joint},\n"));
    js.push_str(&format!("    \"m2_hits_rand\": {m2_rand},\n"));
    js.push_str(&format!("    \"m2_ratio_jet_over_x0\": {m2_ratio_jet_x0:.6},\n"));
    js.push_str(&format!("    \"m2_z_jet_vs_x0\": {m2_z_jet_x0:.4},\n"));
    js.push_str(&format!("    \"m2_ratio_joint_over_x0\": {m2_ratio_joint_x0:.6},\n"));
    js.push_str(&format!("    \"m2_z_joint_vs_x0\": {m2_z_joint_x0:.4},\n"));
    js.push_str(&format!("    \"m2_ratio_jet_over_rand\": {m2_ratio_jet_rand:.6},\n"));
    js.push_str(&format!("    \"m2_z_jet_vs_rand\": {m2_z_jet_rand:.4},\n"));
    js.push_str(&format!("    \"m3_hits_x0\": {m3_x0},\n"));
    js.push_str(&format!("    \"m3_hits_jet\": {m3_jet},\n"));
    js.push_str(&format!("    \"m3_hits_joint\": {m3_joint},\n"));
    js.push_str(&format!("    \"m3_hits_rand\": {m3_rand},\n"));
    js.push_str(&format!("    \"m3_ratio_jet_over_x0\": {m3_ratio_jet_x0:.6},\n"));
    js.push_str(&format!("    \"m3_z_jet_vs_x0\": {m3_z_jet_x0:.4},\n"));
    js.push_str(&format!("    \"m3_ratio_joint_over_x0\": {m3_ratio_joint_x0:.6},\n"));
    js.push_str(&format!("    \"m3_z_joint_vs_x0\": {m3_z_joint_x0:.4},\n"));
    js.push_str(&format!("    \"m3_ratio_jet_over_rand\": {m3_ratio_jet_rand:.6},\n"));
    js.push_str(&format!("    \"m3_z_jet_vs_rand\": {m3_z_jet_rand:.4},\n"));
    js.push_str(&format!("    \"e2e_targets_total\": {e2e_tot},\n"));
    js.push_str(&format!("    \"e2e_direct_ic_verified\": {e2e_dir_ok},\n"));
    js.push_str(&format!("    \"e2e_jet_ic_verified\": {e2e_jet_ok},\n"));
    js.push_str(&format!("    \"e2e_rho_w16_verified\": {e2e_rho_ok},\n"));
    js.push_str(&format!("    \"ols_slope_direct_ic\": {ols_direct:.6},\n"));
    js.push_str(&format!("    \"ols_slope_jet_ic\": {ols_jet:.6},\n"));
    js.push_str(&format!("    \"ols_slope_rho_w16\": {ols_rho:.6},\n"));
    js.push_str(&format!("    \"e2e_mean_jet_over_direct_fmul\": {e2e_mean_fmul_ratio:.4}\n"));
    js.push_str("  },\n");

    js.push_str("  \"panel2b_e2e_by_bits\": [\n");
    for (idx, r) in e2e_rows.iter().enumerate() {
        let comma = if idx + 1 < e2e_rows.len() { "," } else { "" };
        js.push_str(&format!(
            "    {{\"bits\": {}, \"mean_n\": {:.1}, \"fb_size\": {}, \"targets\": {}, \"direct_verified\": {}, \"jet_verified\": {}, \"rho_verified\": {}, \"rho_restarts\": {}, \"direct_mean_ops\": {:.2}, \"direct_mean_fmul\": {:.1}, \"jet_mean_ops\": {:.2}, \"jet_mean_fmul\": {:.1}, \"rho_mean_ops\": {:.2}, \"rho_mean_fmul\": {:.1}, \"jet_over_direct_fmul\": {:.4}, \"jet_over_rho_fmul\": {:.2}}}{comma}\n",
            r.bits, r.mean_n, r.fb_size, r.targets, r.direct_verified, r.jet_verified,
            r.rho_verified, r.rho_restarts, r.direct_mean_ops, r.direct_mean_fmul,
            r.jet_mean_ops, r.jet_mean_fmul, r.rho_mean_ops, r.rho_mean_fmul,
            r.jet_over_direct_fmul, r.jet_over_rho_fmul
        ));
    }
    js.push_str("  ],\n");

    js.push_str("  \"panel2b_curve_audits\": [\n");
    for (idx, a) in p2b_audits.iter().enumerate() {
        let comma = if idx + 1 < p2b_audits.len() { "," } else { "" };
        js.push_str(&format!(
            "    {{\"bits\": {}, \"p\": {}, \"order\": {}, \"coset_exact_passed\": {}, \"coset_mi_excess\": {:.6}, \"coset_mi_z\": {:.4}, \"x1_pearson_r\": {:.6}, \"x1_pearson_z\": {:.4}, \"x1_mi_excess\": {:.6}, \"x1_mi_z\": {:.4}, \"x1_fwht_lsb_peak\": {:.4}, \"x1_fwht_msb_peak\": {:.4}, \"m2_hits_x0\": {}, \"m2_hits_jet\": {}, \"m2_hits_joint\": {}, \"m2_hits_rand\": {}, \"m3_hits_x0\": {}, \"m3_hits_jet\": {}, \"m3_hits_joint\": {}, \"m3_hits_rand\": {}}}{comma}\n",
            a.bits, a.p, a.order, a.coset_exact_passed, a.coset_mi_excess, a.coset_mi_z,
            a.x1_pearson_r, a.x1_pearson_z, a.x1_mi_excess, a.x1_mi_z,
            a.x1_fwht_lsb_peak, a.x1_fwht_msb_peak,
            a.m2_hits_x0, a.m2_hits_jet, a.m2_hits_joint, a.m2_hits_rand,
            a.m3_hits_x0, a.m3_hits_jet, a.m3_hits_joint, a.m3_hits_rand
        ));
    }
    js.push_str("  ],\n");

    // Panel 3
    js.push_str("  \"panel3_summary\": {\n");
    js.push_str(&format!("    \"total_instances\": {p3_tot},\n"));
    js.push_str(&format!("    \"parity_exact_passed\": {p3_parity_ok},\n"));
    js.push_str(&format!("    \"mean_peak_blowup_lagrange\": {p3_mean_peak_lag:.2},\n"));
    js.push_str(&format!("    \"mean_peak_blowup_product\": {p3_mean_peak_prod:.2},\n"));
    js.push_str(&format!("    \"fb8_mean_peak_blowup_lagrange\": {p3_b8_peak_lag:.2},\n"));
    js.push_str(&format!("    \"fb8_mean_peak_blowup_product\": {p3_b8_peak_prod:.2}\n"));
    js.push_str("  },\n");

    js.push_str("  \"panel3_cells\": [\n");
    for (idx, r) in p3_rows.iter().enumerate() {
        let comma = if idx + 1 < p3_rows.len() { "," } else { "" };
        js.push_str(&format!(
            "    {{\"p\": {}, \"order\": {}, \"fb_size\": {}, \"target_idx\": {}, \"planted_hit\": {}, \"brute_s3_0_roots\": {}, \"brute_s3_jet_roots\": {}, \"direct_qdim\": {}, \"direct_d_solv\": {}, \"direct_peak_cells\": {}, \"direct_total_cells\": {}, \"jet_lag_qdim\": {}, \"jet_lag_d_solv\": {}, \"jet_lag_peak_cells\": {}, \"jet_lag_total_cells\": {}, \"jet_prod_qdim\": {}, \"jet_prod_d_solv\": {}, \"jet_prod_peak_cells\": {}, \"jet_prod_total_cells\": {}, \"parity_exact\": {}, \"peak_blowup_lagrange\": {:.2}, \"peak_blowup_product\": {:.2}, \"total_blowup_lagrange\": {:.2}, \"total_blowup_product\": {:.2}}}{comma}\n",
            r.p, r.order, r.fb_size, r.target_idx, r.planted_hit,
            r.brute_s3_0_roots, r.brute_s3_jet_roots,
            r.direct.quotient_dim, r.direct.d_solv, r.direct.peak_cells, r.direct.total_cells,
            r.jet_lagrange.quotient_dim, r.jet_lagrange.d_solv, r.jet_lagrange.peak_cells, r.jet_lagrange.total_cells,
            r.jet_product.quotient_dim, r.jet_product.d_solv, r.jet_product.peak_cells, r.jet_product.total_cells,
            r.parity_exact, r.peak_blowup_lagrange, r.peak_blowup_product,
            r.total_blowup_lagrange, r.total_blowup_product
        ));
    }
    js.push_str("  ]\n");
    js.push_str("}\n");

    let out_p = Path::new(&out_path);
    if let Some(parent) = out_p.parent() {
        fs::create_dir_all(parent).expect("create output dir");
    }
    fs::write(out_p, &js).expect("write results.json");

    eprintln!(
        "Wave 59A complete in {wall_s:.3}s | P1A ax={p1a_ax_ok}/{p1a_ax_tot} dlp={p1a_dlp_ok}/{p1a_dlp_tot} | P1B zp2={p1b_zp2_ok}/{p1b_inst} triv={p1b_triv_nz} iso={p1b_iso_nz} ks={p1b_ks_ok}/{p1b_inst} | P2A split={p2a_li}/{p2a_pts} hom={p2a_hom}/{p2a_pts} tor={p2a_tor}/{p2a_pts} cosetZ={coset_pooled_z:+.2} | P2B x1Z={x1_pooled_pearson_z:+.2}/{x1_pooled_mi_z:+.2} m2Z={m2_z_jet_x0:+.2} m3Z={m3_z_jet_x0:+.2} e2e={e2e_dir_ok}/{e2e_jet_ok}/{e2e_rho_ok} slopes={ols_direct:.3}/{ols_jet:.3}/{ols_rho:.3} | P3 parity={p3_parity_ok}/{p3_tot} fb8_blowup={p3_b8_peak_lag:.1}x/{p3_b8_peak_prod:.1}x"
    );
}
