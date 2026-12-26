//! Exact weight-three census of short Frobenius image families on ECC2K-130.
//! Counts image orbits; it makes no relation-yield or novelty claim.

use std::{collections::BTreeSet, fs::OpenOptions, io::Write, path::Path, time::Instant};

use cryptanalysis_suite::{
    binary_ecc::{curve::point_neg, BinaryPoint, F2mElement},
    cryptanalysis::{
        ecc2k130_index_calculus::{
            curve, normal_weight_orbit_slice, projected_normal_orbit_key, CheckpointBasis, DEGREE,
        },
        koblitz_index_calculus::{points_with_x, KoblitzCurve},
    },
};
use num_bigint::BigUint;
use num_traits::One;
use serde_json::{json, Value};

fn affine_x(point: &BinaryPoint) -> Result<&F2mElement, String> {
    match point {
        BinaryPoint::Affine { x, .. } => Ok(x),
        BinaryPoint::Infinity => Err("endomorphism image is identity".into()),
    }
}

fn orbit_len(curve: &KoblitzCurve, x: &F2mElement) -> u32 {
    let mut current = curve.frobenius_x(x);
    let mut length = 1;
    while current != *x {
        length += 1;
        current = curve.frobenius_x(&current);
    }
    length
}

fn source_images(curve: &KoblitzCurve, point: &BinaryPoint) -> Result<[BinaryPoint; 5], String> {
    let mut phi = point.clone();
    let images = std::array::from_fn(|k| {
        if k == 0 {
            point.clone()
        } else {
            phi = curve.frobenius(&phi);
            curve.add(point, &phi)
        }
    });
    if images[2] != point_neg(&images[1]) {
        return Err("1+tau^2 identity failed".into());
    }
    if images[4] != curve.mul(&images[1], &BigUint::from(3u8)) {
        return Err("1+tau^4 identity failed".into());
    }
    let triple = curve.mul(point, &BigUint::from(3u8));
    let tau = curve.frobenius(point);
    if images[3] != curve.add(&triple, &point_neg(&tau)) {
        return Err("1+tau^3 identity failed".into());
    }
    Ok(images)
}

fn run(output: &Path) -> Result<(), Box<dyn std::error::Error>> {
    let started = Instant::now();
    let curve = curve()?;
    let basis = CheckpointBasis::new()?;
    let candidates = normal_weight_orbit_slice(3, 0, 3_000)?;
    let mut sets: [BTreeSet<BigUint>; 5] = std::array::from_fn(|_| BTreeSet::new());
    let mut source_count = 0usize;
    let mut examples = Vec::<Value>::new();
    for (ordinal, seed) in &candidates {
        let x = basis.from_coordinates(seed)?;
        let Some(lift) = points_with_x(&curve.curve, &x).into_iter().next() else {
            continue;
        };
        let point = curve.mul(&lift, &BigUint::from(4u8));
        if point == BinaryPoint::Infinity {
            continue;
        }
        let mut check = || -> Result<(), String> {
            if curve.mul(&point, &curve.subgroup_order) != BinaryPoint::Infinity {
                return Err("projected source outside prime subgroup".into());
            }
            let images = source_images(&curve, &point)?;
            let mut mapped_keys = Vec::with_capacity(5);
            for (k, image) in images.iter().enumerate() {
                if !curve.curve.is_on_curve(image) {
                    return Err(format!("image {k} off curve"));
                }
                let image_x = affine_x(image)?;
                if points_with_x(&curve.curve, image_x).len() != 2 {
                    return Err(format!("image {k} lacks two rational signs"));
                }
                if orbit_len(&curve, image_x) != DEGREE {
                    return Err(format!("image {k} has short Frobenius orbit"));
                }
                let key = projected_normal_orbit_key(&basis, image_x)?;
                sets[k].insert(key.clone());
                mapped_keys.push(format!("{key:x}"));
            }
            if examples.len() < 4 {
                let mut scalars = Vec::new();
                for (k, image) in images.iter().enumerate().skip(1) {
                    let coefficient = (BigUint::one()
                        + curve
                            .lambda
                            .modpow(&BigUint::from(k), &curve.subgroup_order))
                        % &curve.subgroup_order;
                    if curve.mul(&point, &coefficient) != *image {
                        return Err(format!("image {k} scalar-endomorphism check failed"));
                    }
                    scalars.push(format!("{coefficient:x}"));
                }
                examples.push(json!({"ordinal":ordinal,"seed_hex":format!("{seed:x}"),
                    "mapped_orbit_keys_hex":mapped_keys,"endomorphism_scalars_hex":scalars}));
            }
            Ok(())
        };
        check().map_err(|error| format!("ordinal {ordinal} seed {seed:x}: {error}"))?;
        source_count += 1;
    }
    if candidates.len() != 2_862 || sets[0].len() != 1_392 {
        return Err(format!(
            "prior source census changed: candidates={} base_columns={}",
            candidates.len(),
            sets[0].len()
        )
        .into());
    }
    if sets[1] != sets[2] || examples.len() != 4 {
        return Err("endomorphism duplicate or sample control failed".into());
    }
    let mut pairwise = [[0usize; 5]; 5];
    for i in 0..5 {
        for j in 0..5 {
            pairwise[i][j] = sets[i].intersection(&sets[j]).count();
        }
    }
    let mut union = BTreeSet::new();
    let mut cumulative = Vec::new();
    for set in &sets {
        union.extend(set.iter().cloned());
        cumulative.push(union.len());
    }
    let mut useful = sets[0].clone();
    useful.extend(sets[1].iter().cloned());
    let baseline = useful.len();
    useful.extend(sets[3].iter().cloned());
    useful.extend(sets[4].iter().cloned());
    let report = json!({
        "schema":"ecc2k130.short_endomorphism_pilot/v1",
        "source_weight_max":3,
        "candidate_x_orbits":candidates.len(),
        "rational_projected_inputs":source_count,
        "image_names":["P","(1+tau)P","(1+tau^2)P","(1+tau^3)P","(1+tau^4)P"],
        "individual_orbit_columns":sets.iter().map(BTreeSet::len).collect::<Vec<_>>(),
        "pairwise_overlap_columns":pairwise,
        "cumulative_union_columns":cumulative,
        "original_adjacent_union_columns":baseline,
        "useful_four_image_union_columns":useful.len(),
        "useful_four_image_signed_points":useful.len()*262,
        "gain_over_original_adjacent":useful.len() as f64 / baseline as f64,
        "sample_scalar_checks":examples,
        "all_sources_subgroup_checked":true,
        "all_images_subgroup_by_endomorphism_closure":true,
        "all_images_on_curve_rational_full_orbit_checked":true,
        "elapsed_s":started.elapsed().as_secs_f64(),
    });
    let mut file = OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(output)?;
    serde_json::to_writer_pretty(&mut file, &report)?;
    file.write_all(b"\n")?;
    file.sync_all()?;
    println!("{}", report);
    Ok(())
}

fn main() {
    let args: Vec<_> = std::env::args().collect();
    if args.len() != 2 {
        eprintln!("usage: ecc2k130_short_endomorphism_pilot OUTPUT.json");
        std::process::exit(2);
    }
    if let Err(error) = run(Path::new(&args[1])) {
        eprintln!("{error}");
        std::process::exit(1);
    }
}
