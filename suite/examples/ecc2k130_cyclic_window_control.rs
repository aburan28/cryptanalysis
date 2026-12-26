//! Constructed exact five-point control and public-target circuit size for
//! the Frobenius-cyclic 22-coordinate source. No ordinary target is solved.

use std::{fs::OpenOptions, io::Write, path::Path, time::Instant};

use cryptanalysis_suite::{
    binary_ecc::{BinaryPoint, F2mElement},
    cryptanalysis::{
        binary_semaev_s6::verify_projected_five_sum,
        ecc2k130_index_calculus::{curve, normal_frobenius_cycle, target, CheckpointBasis, DEGREE},
        koblitz_index_calculus::points_with_x,
        projected_five_sat::encode_projected_five_s3_cyclic_window,
        projected_five_union_sat::encode_projected_five_union_s3_masked_karatsuba128,
        projected_window_sat::{add_cyclic_window, contains_normal_window, window_starts},
        sat::{SolveResult, Solver},
    },
};
use num_bigint::BigUint;
use num_traits::Zero;
use serde_json::json;

fn toy_control() -> Result<(), String> {
    for mask in 0u8..128 {
        let bits: Vec<_> = (0..7).map(|i| mask & (1 << i) != 0).collect();
        let starts = window_starts(&bits, 3);
        if starts.len() > 1 {
            return Err(format!("toy mask {mask} has multiple chart starts"));
        }
        let mut solver = Solver::new(7);
        add_cyclic_window(&mut solver, 1, &[0, 1, 2, 3, 4, 5, 6], 3)?;
        for (i, bit) in bits.into_iter().enumerate() {
            solver.add_clause(vec![if bit { i as i32 + 1 } else { -(i as i32 + 1) }]);
        }
        if (solver.solve() == SolveResult::Sat) != (starts.len() == 1) {
            return Err(format!("toy mask {mask} CNF/predicate disagreement"));
        }
    }
    Ok(())
}

fn affine_x(point: &BinaryPoint) -> Result<F2mElement, String> {
    match point {
        BinaryPoint::Affine { x, .. } => Ok(x.clone()),
        BinaryPoint::Infinity => Err("constructed partial sum is identity".into()),
    }
}

fn run(output: &Path) -> Result<(), Box<dyn std::error::Error>> {
    let started = Instant::now();
    toy_control()?;
    let curve = curve()?;
    let basis = CheckpointBasis::new()?;
    let cycle = normal_frobenius_cycle()?;
    for i in 0..DEGREE as usize {
        let seed = BigUint::from(1u8) << cycle[i];
        let x = basis.from_coordinates(&seed)?;
        let next = basis.to_coordinates(&curve.frobenius_x(&x))?;
        if next != BigUint::from(1u8) << cycle[(i + 1) % DEGREE as usize] {
            return Err("normal coordinate cycle disagrees with exact field Frobenius".into());
        }
    }
    let controls_s = started.elapsed().as_secs_f64();
    let mut seeds = Vec::new();
    let mut points = Vec::new();
    let mut sum = BinaryPoint::Infinity;
    for pattern in 0usize..(1 << 21) {
        if seeds.len() == 5 {
            break;
        }
        let mut seed = BigUint::zero();
        seed.set_bit(cycle[0] as u64, true);
        for offset in 1..22 {
            if pattern & (1 << (offset - 1)) != 0 {
                seed.set_bit(cycle[offset] as u64, true);
            }
        }
        if !contains_normal_window(&seed, &cycle, 22) {
            continue;
        }
        let x = basis.from_coordinates(&seed)?;
        let Some(lift) = points_with_x(&curve.curve, &x).into_iter().next() else {
            continue;
        };
        let projected = curve.mul(&lift, &BigUint::from(4u8));
        if projected == BinaryPoint::Infinity {
            continue;
        }
        let candidate = curve.add(&sum, &projected);
        if candidate == BinaryPoint::Infinity {
            continue;
        }
        sum = candidate;
        seeds.push(seed);
        points.push(projected);
    }
    if seeds.len() != 5 {
        return Err("could not construct five distinct cyclic-window source points".into());
    }
    let seeds: [BigUint; 5] = seeds.try_into().map_err(|_| "wrong seed count")?;
    let constructed = sum;
    let mut bridges = Vec::new();
    let mut partial = BinaryPoint::Infinity;
    for (i, point) in points.iter().take(4).enumerate() {
        partial = curve.add(&partial, point);
        if i > 0 {
            bridges.push(affine_x(&partial)?);
        }
    }
    let bridges: [F2mElement; 3] = bridges.try_into().map_err(|_| "wrong bridge count")?;
    let constructed_at = Instant::now();
    let mut positive = encode_projected_five_s3_cyclic_window(&curve, &constructed, 22)?;
    let lowered = positive.solver.lower_short_xors_to_cnf(4)?;
    let positive_counts = json!({"vars":positive.solver.n_vars(),
        "clauses":positive.solver.n_original_clauses(),"xors":positive.solver.n_xors()});
    for (i, seed) in seeds.iter().enumerate() {
        let actual = positive.fix_projected_seed(&curve, i, seed)?;
        if actual != points[i] {
            return Err("fixed projected seed did not reconstruct constructed point".into());
        }
    }
    for (i, x) in bridges.iter().enumerate() {
        positive.fix_bridge_abscissa(i, x)?;
    }
    let positive_status = positive.solver.solve();
    if positive_status != SolveResult::Sat {
        return Err("fixed constructed cyclic-window sum was not SAT".into());
    }
    let decoded = positive.seed_coordinates();
    if decoded != seeds
        || decoded
            .iter()
            .any(|seed| !contains_normal_window(seed, &cycle, 22))
        || verify_projected_five_sum(&constructed, &decoded, 22)?.is_none()
    {
        return Err("fixed constructed SAT model failed independent group/S6 replay".into());
    }
    let positive_s = constructed_at.elapsed().as_secs_f64();
    drop(positive);
    let altered = curve.add(&constructed, &curve.curve.generator);
    if altered == BinaryPoint::Infinity || altered == constructed {
        return Err("invalid altered constructed target".into());
    }
    let negative_at = Instant::now();
    let mut negative = encode_projected_five_s3_cyclic_window(&curve, &altered, 22)?;
    negative.solver.lower_short_xors_to_cnf(4)?;
    for (i, seed) in seeds.iter().enumerate() {
        negative.fix_projected_seed(&curve, i, seed)?;
    }
    for (i, x) in bridges.iter().enumerate() {
        negative.fix_bridge_abscissa(i, x)?;
    }
    let negative_status = negative.solver.solve();
    if negative_status != SolveResult::Unsat {
        return Err("altered fixed cyclic-window target was not UNSAT".into());
    }
    let negative_s = negative_at.elapsed().as_secs_f64();
    drop(negative);
    let public_at = Instant::now();
    let public_q = target(&curve)?;
    let mut public = encode_projected_five_s3_cyclic_window(&curve, &public_q, 22)?;
    let public_lowered = public.solver.lower_short_xors_to_cnf(4)?;
    let public_counts = json!({"vars":public.solver.n_vars(),
        "clauses":public.solver.n_original_clauses(),"xors":public.solver.n_xors()});
    let public_setup_s = public_at.elapsed().as_secs_f64();
    let report = json!({
        "schema":"ecc2k130.cyclic_window_control/v1",
        "window":22,"toy_masks_checked":128,"frobenius_bits_checked":131,
        "constructed_seeds_hex":seeds.map(|seed|format!("{seed:x}")),
        "constructed_target_x_hex":format!("{:x}",affine_x(&constructed)?.to_biguint()),
        "positive_status":"sat_group_s6_signed_row_verified",
        "negative_status":"unsat_fixed_wires",
        "positive_short_xor_lowering":{"rows":lowered.0,"clauses_added":lowered.1},
        "public_short_xor_lowering":{"rows":public_lowered.0,"clauses_added":public_lowered.1},
        "positive_counts":positive_counts,"public_counts":public_counts,
        "controls_s":controls_s,"positive_s":positive_s,"negative_s":negative_s,
        "public_setup_s":public_setup_s,"total_s":started.elapsed().as_secs_f64()
    });
    let mut file = OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(output)?;
    serde_json::to_writer_pretty(&mut file, &report)?;
    file.write_all(b"\n")?;
    file.sync_all()?;
    println!("{report}");
    Ok(())
}

fn baseline(output: &Path) -> Result<(), Box<dyn std::error::Error>> {
    let started = Instant::now();
    let curve = curve()?;
    let q = target(&curve)?;
    let mut encoding =
        encode_projected_five_union_s3_masked_karatsuba128(&curve, &q, 5, [false; 5])?;
    let lowered = encoding.solver.lower_short_xors_to_cnf(4)?;
    let report = json!({
        "schema":"ecc2k130.cyclic_window_matched_baseline/v1",
        "source":"normal_weight_at_most_five",
        "adjacent_mask":[false,false,false,false,false],
        "product":"karatsuba_threshold_128",
        "short_xor_cutoff":4,
        "short_xors_lowered":lowered.0,
        "cnf_clauses_added":lowered.1,
        "vars":encoding.solver.n_vars(),
        "clauses":encoding.solver.n_original_clauses(),
        "xors":encoding.solver.n_xors(),
        "total_s":started.elapsed().as_secs_f64()
    });
    let mut file = OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(output)?;
    serde_json::to_writer_pretty(&mut file, &report)?;
    file.write_all(b"\n")?;
    file.sync_all()?;
    println!("{report}");
    Ok(())
}

fn main() {
    let args: Vec<_> = std::env::args().collect();
    let result = match args.as_slice() {
        [_, output] => run(Path::new(output)),
        [_, mode, output] if mode == "baseline" => baseline(Path::new(output)),
        _ => {
            eprintln!("usage: ecc2k130_cyclic_window_control [baseline] OUTPUT.json");
            std::process::exit(2);
        }
    };
    if let Err(error) = result {
        eprintln!("{error}");
        std::process::exit(1);
    }
}
