//! Frobenius-cyclic source charts for the exact ECC2K-130 projected base.
//! A selected occupied start and a short support window uniquely encode
//! every nonzero source coordinate when the window is less than half a cycle.

use num_bigint::BigUint;

use crate::cryptanalysis::projected_weight_sat::add_at_most;
use crate::cryptanalysis::sat::Solver;

/// Return every occupied start whose following `window` cycle slots contain
/// the entire support. For the declared 131-cycle, window 22, at most one
/// exists; the empty vector is excluded because its projection is identity.
pub fn window_starts(bits: &[bool], window: usize) -> Vec<usize> {
    let n = bits.len();
    if window == 0 || window * 2 >= n {
        return Vec::new();
    }
    (0..n)
        .filter(|&start| bits[start] && (0..n).all(|i| !bits[i] || (i + n - start) % n < window))
        .collect()
}

/// Whether a 131-bit normal-coordinate vector is in the cyclic-window base.
pub fn contains_normal_window(seed: &BigUint, cycle: &[usize; 131], window: usize) -> bool {
    seed.bits() <= 131
        && window_starts(
            &cycle
                .iter()
                .map(|&slot| seed.bit(slot as u64))
                .collect::<Vec<_>>(),
            window,
        )
        .len()
            == 1
}

/// Exact one-hot SAT chart selector. `normal` is the first of `cycle.len()`
/// normal-coordinate variables; `cycle` lists their indices in Frobenius order.
pub fn add_cyclic_window(
    solver: &mut Solver,
    normal: u32,
    cycle: &[usize],
    window: usize,
) -> Result<u32, String> {
    let n = cycle.len();
    if n == 0 || window == 0 || window * 2 >= n {
        return Err("cyclic window must be shorter than half a nonempty cycle".into());
    }
    let mut seen = vec![false; n];
    for &slot in cycle {
        if slot >= n || seen[slot] {
            return Err("cyclic window requires a permutation".into());
        }
        seen[slot] = true;
    }
    let selectors = *solver.add_vars(n as u32).start();
    let lits: Vec<u32> = (0..n).map(|i| selectors + i as u32).collect();
    solver.add_clause(lits.iter().map(|&lit| lit as i32).collect());
    add_at_most(solver, &lits, 1);
    for start in 0..n {
        let selector = -((selectors + start as u32) as i32);
        solver.add_clause(vec![selector, (normal + cycle[start] as u32) as i32]);
        for offset in window..n {
            solver.add_clause(vec![
                selector,
                -((normal + cycle[(start + offset) % n] as u32) as i32),
            ]);
        }
    }
    Ok(selectors)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cryptanalysis::ecc2k130_index_calculus::{normal_frobenius_cycle, CheckpointBasis};
    use crate::cryptanalysis::sat::SolveResult;

    #[test]
    fn toy_seven_cycle_chart_matches_exhaustive_predicate() {
        for mask in 0u8..128 {
            let bits: Vec<_> = (0..7).map(|i| mask & (1 << i) != 0).collect();
            let starts = window_starts(&bits, 3);
            assert!(starts.len() <= 1, "mask {mask}");
            let mut solver = Solver::new(7);
            add_cyclic_window(&mut solver, 1, &[0, 1, 2, 3, 4, 5, 6], 3).unwrap();
            for (i, bit) in bits.into_iter().enumerate() {
                solver.add_clause(vec![if bit { i as i32 + 1 } else { -(i as i32 + 1) }]);
            }
            assert_eq!(solver.solve() == SolveResult::Sat, starts.len() == 1);
        }
    }

    #[test]
    fn exact_normal_cycle_matches_field_frobenius() {
        let cycle = normal_frobenius_cycle().unwrap();
        let basis = CheckpointBasis::new().unwrap();
        let curve = crate::cryptanalysis::ecc2k130_index_calculus::curve().unwrap();
        for i in 0..131 {
            let seed = BigUint::from(1u8) << cycle[i];
            let x = basis.from_coordinates(&seed).unwrap();
            let next = basis.to_coordinates(&curve.frobenius_x(&x)).unwrap();
            assert_eq!(next, BigUint::from(1u8) << cycle[(i + 1) % 131]);
            assert!(contains_normal_window(&seed, &cycle, 22));
        }
        assert!(!contains_normal_window(&BigUint::from(0u8), &cycle, 22));
    }
}
