use std::thread;
use std::time::Instant;
use rust_cover_ic::ec::*;
use rust_cover_ic::field::*;
use rust_cover_ic::tower_walk::*;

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
    let cfg = [(16u32, 3u32), (18, 4), (20, 5), (22, 6)];
    let rows: Vec<String> = thread::scope(|s| {
        let hs: Vec<_> = cfg.iter().map(|&(bits, dp_bits)| {
            s.spawn(move || {
                let c = find_nist_curve(bits, 0x7000 + bits as u64);
                let mut meqs = Vec::new();
                let mut dps = Vec::new();
                for ti in 0..4u64 {
                    let mut sk = Rng64(0x7777_0000 ^ ((bits as u64) << 8) ^ ti);
                    let d = sk.range(2, c.n - 1);
                    let mut z = OpCounter::default();
                    let q = c.mul(d, c.g, &mut z);
                    let r = arm_dp_pollard_rho(&c, q, dp_bits, 0x4444_0000 + ti);
                    assert!(r.solved && r.d == Some(d));
                    meqs.push(r.meq);
                    dps.push(r.dp_stored);
                }
                meqs.sort_by(|a, b| a.partial_cmp(b).unwrap());
                let med = 0.5 * (meqs[1] + meqs[2]);
                let avg_dp = dps.iter().sum::<usize>() as f64 / 4.0;
                format!("    {{\"bits\": {}, \"dp_bits\": {}, \"p\": {}, \"n\": {}, \"solved\": 4, \"median_meq\": {:.1}, \"log2_meq\": {:.3}, \"mean_dp_stored\": {:.1}}}",
                    bits, dp_bits, c.p, c.n, med, med.log2(), avg_dp)
            })
        }).collect();
        hs.into_iter().map(|h| h.join().unwrap()).collect()
    });
    println!("{{\n  \"elapsed_sec\": {:.3},\n  \"lead19_dp_rho_16_22bit\": [\n{}\n  ]\n}}", t0.elapsed().as_secs_f64(), rows.join(",\n"));
}
