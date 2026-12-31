use std::thread;
use std::time::Instant;
use rust_cover_ic::cover4::*;
use rust_cover_ic::ec::*;
use rust_cover_ic::field::*;
use rust_cover_ic::galois_sieve::*;

fn find_nist_curve(bitlen: u32, seed: u64) -> Curve {
    let mut rng = Rng64(seed);
    let lo = (1u64 << (bitlen - 1)) + 1;
    let hi = (1u64 << bitlen) - 1;
    loop {
        let p = rng.range(lo, hi) | 1;
        if !is_prime_u64(p) || p % 3 == 0 { continue; }
        for b in 1..200u64 {
            let disc = ((4i128 * (-27i128) + 27i128 * (b as i128) * (b as i128)).rem_euclid(p as i128)) as u64;
            if disc == 0 { continue; }
            let n = Curve::count_points_naive(p, b);
            if is_prime_u64(n) && n != p {
                let mut oc = OpCounter::default();
                for gx in 1..p {
                    let rhs = (((gx as u128 * gx as u128 % p as u128) * gx as u128
                        + (p as u128 - 3) * gx as u128 + b as u128) % p as u128) as u64;
                    if legendre(rhs, p, &mut oc) == 1 {
                        if let Some(gy) = mod_sqrt(rhs, p, &mut oc) {
                            let g = Point::Aff(gx, gy.min(p - gy));
                            let c = Curve::new(p, b, n, g);
                            if c.mul(n, g, &mut oc) == Point::Inf { return c; }
                        }
                    }
                }
            }
        }
    }
}

fn main() {
    let t0 = Instant::now();
    let pairs: Vec<(Curve, Deg4Cover)> = vec![
        (Curve::new(641, 1, 643, Point::Aff(1, 154)), Deg4Cover { p: 641, b: 1, s: 1, p4: [514, 0, 130, 496, 183], h3: [320, 3, 2, 1], f6: [617, 353, 500, 637, 621, 170, 620] }),
        (Curve::new(587, 9, 599, Point::Aff(1, 226)), Deg4Cover { p: 587, b: 9, s: 0, p4: [63, 0, 500, 469, 337], h3: [457, 3, 0, 1], f6: [517, 358, 412, 0, 474, 558, 525] }),
        (Curve::new(881, 36, 887, Point::Aff(2, 379)), Deg4Cover { p: 881, b: 36, s: 0, p4: [362, 0, 270, 680, 746], h3: [744, 3, 0, 1], f6: [823, 782, 648, 872, 830, 522, 699] }),
        (Curve::new(709, 9, 683, Point::Aff(1, 113)), Deg4Cover { p: 709, b: 9, s: 0, p4: [533, 0, 641, 323, 34], h3: [263, 3, 0, 1], f6: [348, 418, 637, 354, 421, 393, 216] }),
    ];

    let (deg4_out, union_out): (Vec<String>, Vec<String>) = thread::scope(|s| {
        let h1: Vec<_> = pairs.iter().map(|(c, cov)| {
            s.spawn(move || {
                assert!(cov.verify_identity(), "Deg4 polynomial identity failed!");
                let rc = exhaustive_cover4_rank_ceiling(c, cov, 0.25);
                assert_eq!(rc.distinct_rels, rc.verified_pushforward);
                assert!(rc.rank < rc.b_size);
                format!(
                    "    {{\"p\": {}, \"B\": {}, \"distinct_x\": {}, \"distinct_rels\": {}, \"rank\": {}, \"pred_B2_p\": {:.1}, \"ratio\": {:.3}}}",
                    rc.p, rc.b_size, rc.distinct_x, rc.distinct_rels, rc.rank, rc.predicted_b2_over_p,
                    rc.distinct_rels as f64 / rc.predicted_b2_over_p.max(1e-9)
                )
            })
        }).collect();

        let h2: Vec<_> = pairs.iter().map(|(c, cov)| {
            s.spawn(move || {
                let u = test_multi_cover_union(c, cov, 0.25);
                format!(
                    "    {{\"p\": {}, \"B_E\": {}, \"rels_deg3\": {}, \"rels_deg4\": {}, \"rank_deg3\": {}, \"rank_deg4\": {}, \"rank_union\": {}, \"pred_single\": {:.1}}}",
                    u.p, u.b_e, u.rels_deg3, u.rels_deg4, u.rank_deg3, u.rank_deg4, u.rank_union, u.predicted_single_b2_over_p
                )
            })
        }).collect();

        (h1.into_iter().map(|h| h.join().unwrap()).collect(), h2.into_iter().map(|h| h.join().unwrap()).collect())
    });

    let rho_out: Vec<String> = thread::scope(|s| {
        let mut hs = Vec::new();
        for bits in [16u32, 18u32, 20u32] {
            hs.push(s.spawn(move || {
                let c = find_nist_curve(bits, 0xABCD_0000 + bits as u64);
                let mut meqs = Vec::new();
                for ti in 0..4u64 {
                    let mut sk = Rng64(0x9999_0000 ^ ((bits as u64) << 8) ^ ti);
                    let d = sk.range(2, c.n - 1);
                    let mut z = OpCounter::default();
                    let q = c.mul(d, c.g, &mut z);
                    let (sol, oc, _) = arm_pollard_rho(&c, q, 0x5555_0000 + ti);
                    assert_eq!(sol, Some(d));
                    meqs.push(oc.meq());
                }
                meqs.sort_by(|a, b| a.partial_cmp(b).unwrap());
                let med = 0.5 * (meqs[1] + meqs[2]);
                format!("    {{\"bits\": {}, \"p\": {}, \"n\": {}, \"solved\": 4, \"median_meq_rho\": {:.1}, \"log2_meq\": {:.3}}}",
                    bits, c.p, c.n, med, med.log2())
            }));
        }
        hs.into_iter().map(|h| h.join().unwrap()).collect()
    });

    println!(
        "{{\n  \"elapsed_sec\": {:.3},\n  \"lead13_deg4_rank_ceiling\": [\n{}\n  ],\n  \"lead13_rho_16_20bit\": [\n{}\n  ],\n  \"lead14_multi_cover_union\": [\n{}\n  ]\n}}",
        t0.elapsed().as_secs_f64(),
        deg4_out.join(",\n"),
        rho_out.join(",\n"),
        union_out.join(",\n")
    );
}
