//! Registered micro-benchmark (component M) of study `hec-fq2mul-20261215`:
//! the per-product cost of `Fp::mul` over F_(p^2) with `--fast-fq-mul` off and
//! on, in one process, on a serial dependency chain so each product waits for
//! the previous one. Deterministic companion to the wall-time A/B; it is not a
//! substitute for it. `#[ignore]`d so it never runs in the ordinary suite:
//!
//!   cargo test --release --test mul_bench -- --ignored --nocapture
//!
//! Asserts the two chains end on the same field element, so a ratio is only
//! ever reported for products that agree. `[pcc:unverified]`
use cryptanalysis_suite::highgenus::fp::Fp;
use cryptanalysis_suite::highgenus::fpext::{fast_small_k, set_fast_small_k};
use num_bigint::BigUint;
use rand::rngs::StdRng;
use rand::SeedableRng;

#[test]
#[ignore]
fn fq2_mul_microbenchmark() {
    const N: usize = 8_000_000;
    assert!(!fast_small_k(), "the flag must start off");
    println!("study hec-fq2mul-20261215, component M: F_(p^2) product, N = {N} per arm");
    for &p in &[101u64, 163, 197] {
        let f = Fp::new_ext(&BigUint::from(p), 2).unwrap();
        let mut rng = StdRng::seed_from_u64(0x6a2b345e ^ p);
        let a0 = f.random(&mut rng);
        let b0 = f.random(&mut rng);

        let mut arm = |on: bool| {
            set_fast_small_k(on);
            let t = std::time::Instant::now();
            let mut a = a0;
            for _ in 0..N {
                a = f.mul(a, b0);
            }
            let secs = t.elapsed().as_secs_f64();
            set_fast_small_k(false);
            (secs, a)
        };

        let (off, end_off) = arm(false);
        let (on, end_on) = arm(true);
        assert_eq!(end_off, end_on, "p={p}: the two chains must end on the same element");
        println!(
            "M p={p} k=2 N={N} off={off:.4}s ({:.2} ns/mul) on={on:.4}s ({:.2} ns/mul) ratio={:.4}",
            off * 1e9 / N as f64,
            on * 1e9 / N as f64,
            on / off
        );
    }
    assert!(!fast_small_k(), "the flag must be left off");
}
