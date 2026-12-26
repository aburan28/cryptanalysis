//! Cursor-based exact ECC2K-130 projected-base census shard. This records
//! factor-base candidates and costs; it does not find group-sum relations.

use std::{
    collections::BTreeSet,
    fs::OpenOptions,
    io::{BufWriter, Write},
    path::PathBuf,
    time::Instant,
};

use cryptanalysis_suite::cryptanalysis::{
    ecc2k130_index_calculus::{
        cofactor_four_abscissa, curve, normal_weight_orbit_slice, projected_normal_orbit_key,
        CheckpointBasis,
    },
    koblitz_index_calculus::points_with_x,
};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args().collect();
    if args.len() != 4 {
        return Err("usage: ecc2k130_weight5_census_shard START LIMIT OUTPUT.tsv".into());
    }
    let start: usize = args[1].parse()?;
    let limit: usize = args[2].parse()?;
    let path = PathBuf::from(&args[3]);
    let started = Instant::now();
    let curve = curve()?;
    let basis = CheckpointBasis::new()?;
    let candidates = normal_weight_orbit_slice(5, start, limit)?;
    let enumeration_seconds = started.elapsed().as_secs_f64();
    let file = OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(&path)?;
    let mut output = BufWriter::with_capacity(1 << 20, file);
    writeln!(
        output,
        "# ecc2k130 projected normal weight<=5 start={start} limit={limit}"
    )?;
    writeln!(
        output,
        "# index\tseed_hex\tlifts\tprojected_orbit_key_or_status"
    )?;
    let mut rational = 0usize;
    let mut projected = 0usize;
    let mut unique = BTreeSet::new();
    for (index, seed) in &candidates {
        let x = basis.from_coordinates(seed)?;
        let lifts = points_with_x(&curve.curve, &x);
        let key = if lifts.is_empty() {
            "no_lift".to_owned()
        } else {
            rational += 1;
            match cofactor_four_abscissa(&x, &curve.curve.b, &curve.curve.irreducible) {
                None => "identity".to_owned(),
                Some(projected_x) => {
                    projected += 1;
                    let key = projected_normal_orbit_key(&basis, &projected_x)?;
                    unique.insert(key.clone());
                    format!("{key:x}")
                }
            }
        };
        writeln!(output, "{index}\t{seed:x}\t{}\t{key}", lifts.len())?;
    }
    let next = candidates.last().map_or(start, |(index, _)| index + 1);
    writeln!(output, "# END next={next} records={}", candidates.len())?;
    output.flush()?;
    eprintln!(
        "start={start} limit={limit} next={next} records={} rational={rational} projected={projected} unique_in_shard={} enumeration_s={enumeration_seconds:.3} total_s={:.3} bytes={}",
        candidates.len(),
        unique.len(),
        started.elapsed().as_secs_f64(),
        path.metadata()?.len()
    );
    Ok(())
}
