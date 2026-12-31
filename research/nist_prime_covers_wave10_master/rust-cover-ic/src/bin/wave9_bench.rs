use std::thread;
use std::time::Instant;
use rust_cover_ic::ec::*;
use rust_cover_ic::field::*;
use rust_cover_ic::k_cover_union::*;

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
                let c = find_nist_curve(bits, 0x9000 + bits as u64);
                let steps = run_k_cover_union(&c, 5, 0.20);
                steps.into_iter().map(|st| {
                    format!("    {{\"bits\": {}, \"p\": {}, \"k\": {}, \"B_E\": {}, \"total_rels\": {}, \"union_rank\": {}, \"rank_ratio\": {:.3}, \"total_meq\": {:.1}}}",
                        bits, c.p, st.k, st.b_e, st.total_rels, st.union_rank, st.union_rank as f64 / st.b_e as f64, st.total_ops_meq)
                }).collect::<Vec<_>>()
            })
        }).collect();
        hs.into_iter().flat_map(|h| h.join().unwrap()).collect()
    });
    println!("{{\n  \"elapsed_sec\": {:.3},\n  \"lead25_k_cover_union_rust\": [\n{}\n  ]\n}}", t0.elapsed().as_secs_f64(), rows.join(",\n"));
}
