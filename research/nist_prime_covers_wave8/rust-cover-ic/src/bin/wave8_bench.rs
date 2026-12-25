use std::thread;
use std::time::Instant;
use rust_cover_ic::cover_ic::*;
use rust_cover_ic::ec::*;
use rust_cover_ic::field::*;
use rust_cover_ic::semaev_m3::*;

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
    let rows: Vec<String> = thread::scope(|s| {
        let hs: Vec<_> = [10u32, 12u32, 14u32].iter().map(|&bits| {
            s.spawn(move || {
                let c = find_nist_curve(bits, 0x8000 + bits as u64);
                let mut r_rho = Vec::new();
                let mut r_m2 = Vec::new();
                let mut r_m3 = Vec::new();
                for ti in 0..4u64 {
                    let mut sk = Rng64(0x8888_0000 ^ ((bits as u64) << 8) ^ ti);
                    let d = sk.range(2, c.n - 1);
                    let mut z = OpCounter::default();
                    let q = c.mul(d, c.g, &mut z);
                    let (dr, ocr, _) = arm_pollard_rho(&c, q, 0x100 + ti);
                    assert_eq!(dr, Some(d));
                    let m2 = arm_direct_ic_e(&c, q, 0x200 + ti);
                    assert!(m2.solved && m2.d == Some(d));
                    let m3 = arm_semaev_m3(&c, q, 0x300 + ti);
                    assert!(m3.solved && m3.d == Some(d));
                    r_rho.push(ocr.meq());
                    r_m2.push(m2.ops.meq());
                    r_m3.push(m3.meq);
                }
                r_rho.sort_by(|a, b| a.partial_cmp(b).unwrap());
                r_m2.sort_by(|a, b| a.partial_cmp(b).unwrap());
                r_m3.sort_by(|a, b| a.partial_cmp(b).unwrap());
                let mr = 0.5 * (r_rho[1] + r_rho[2]);
                let m2m = 0.5 * (r_m2[1] + r_m2[2]);
                let m3m = 0.5 * (r_m3[1] + r_m3[2]);
                format!("    {{\"bits\": {}, \"p\": {}, \"solved\": 4, \"median_meq_rho\": {:.1}, \"median_meq_m2\": {:.1}, \"median_meq_semaev_m3\": {:.1}, \"ratio_m3_vs_rho\": {:.2}, \"ratio_m3_vs_m2\": {:.2}}}",
                    bits, c.p, mr, m2m, m3m, m3m / mr, m3m / m2m)
            })
        }).collect();
        hs.into_iter().map(|h| h.join().unwrap()).collect()
    });
    println!("{{\n  \"elapsed_sec\": {:.3},\n  \"lead22_semaev_m3_rust\": [\n{}\n  ]\n}}", t0.elapsed().as_secs_f64(), rows.join(",\n"));
}
