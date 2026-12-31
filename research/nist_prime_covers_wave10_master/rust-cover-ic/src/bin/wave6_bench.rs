use std::thread;
use std::time::Instant;
use rust_cover_ic::cover2_bielliptic::*;
use rust_cover_ic::ec::*;
use rust_cover_ic::field::*;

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
    let rungs = [12u32, 14u32, 16u32];
    let rows: Vec<String> = thread::scope(|s| {
        let hs: Vec<_> = rungs.iter().map(|&bits| {
            s.spawn(move || {
                let c = find_nist_curve(bits, 0x6000 + bits as u64);
                let mut out = Vec::new();
                for frac in [0.10, 0.25] {
                    let bc = exhaustive_bielliptic_rank_ceiling(&c, 1, frac);
                    assert!(bc.rank < bc.b_size);
                    out.push(format!(
                        "    {{\"bits\": {}, \"p\": {}, \"b_frac\": {:.2}, \"B\": {}, \"distinct_x\": {}, \"lifted\": {}, \"distinct_rels\": {}, \"rank\": {}, \"pred_B2_p\": {:.1}}}",
                        bits, bc.p, frac, bc.b_size, bc.distinct_x, bc.lifted_pairs, bc.distinct_rels, bc.rank, bc.pred_b2_over_p
                    ));
                }
                out
            })
        }).collect();
        hs.into_iter().flat_map(|h| h.join().unwrap()).collect()
    });
    println!("{{\n  \"elapsed_sec\": {:.3},\n  \"lead16_bielliptic_rank_ceiling\": [\n{}\n  ]\n}}", t0.elapsed().as_secs_f64(), rows.join(",\n"));
}
