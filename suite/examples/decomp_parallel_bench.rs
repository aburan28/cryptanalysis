//! Benchmark comparing sequential vs parallel decomposition.
//!
//! Measures the speedup from parallelizing the outer loop in the
//! Semaev pairs-and-solve decomposition.

use cryptanalysis_suite::cryptanalysis::semaev_decomp::{decompose, decompose_parallel, Gf2};
use cryptanalysis_suite::cryptanalysis::koblitz_index_calculus::find_irreducible_sparse;
use std::time::Instant;

fn main() {
    println!("ECC2K-130 IC Decomposition Benchmark: Sequential vs Parallel");
    println!("=============================================================\n");
    
    // Test at various factor base dimensions
    for l in [7, 8, 9] {
        let n = 3 * l; // Field degree for this factor base size
        let irr = find_irreducible_sparse(n).expect("irreducible poly");
        let gf = Gf2::new(&irr);
        
        println!("l = {}, n = {}:", l, n);
        
        // Generate test targets that don't decompose
        let mut targets = Vec::new();
        let mut seed = 0x12345678u64;
        for _ in 0..100 {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            let target = (seed >> 32) & ((1u64 << n) - 1);
            if decompose(target, l, &gf).is_none() {
                targets.push(target);
            }
            if targets.len() >= 20 {
                break;
            }
        }
        
        if targets.is_empty() {
            println!("  No non-decomposing targets found, skipping\n");
            continue;
        }
        
        // Benchmark sequential
        let start = Instant::now();
        for &target in &targets {
            let _ = decompose(target, l, &gf);
        }
        let seq_duration = start.elapsed();
        
        // Benchmark parallel
        let start = Instant::now();
        for &target in &targets {
            let _ = decompose_parallel(target, l, &gf);
        }
        let par_duration = start.elapsed();
        
        let speedup = seq_duration.as_secs_f64() / par_duration.as_secs_f64();
        
        println!("  Targets tested: {}", targets.len());
        println!("  Sequential: {:.3}s ({:.3}s/target)", 
                 seq_duration.as_secs_f64(),
                 seq_duration.as_secs_f64() / targets.len() as f64);
        println!("  Parallel:   {:.3}s ({:.3}s/target)", 
                 par_duration.as_secs_f64(),
                 par_duration.as_secs_f64() / targets.len() as f64);
        println!("  Speedup:    {:.2}x\n", speedup);
    }
    
    println!("Note: Speedup is limited by memory bandwidth and serial batch inversion.");
    println!("For relation collection, the decomposition is the bottleneck, so this");
    println!("speedup directly translates to faster IC runs.");
}