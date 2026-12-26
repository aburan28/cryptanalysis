//! Export the exact public ECC2K-130 five-sum SAT screen for an XOR-aware
//! solver. This writes a candidate system, not a relation or challenge solve.

use std::{
    fs::OpenOptions,
    io::{BufWriter, Write},
    path::PathBuf,
    time::Instant,
};

use cryptanalysis_suite::cryptanalysis::{
    ecc2k130_index_calculus::{curve, target},
    projected_five_sat::encode_projected_five_s3,
    sat::write_dimacs_xor,
};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let output_path = PathBuf::from(
        std::env::args()
            .nth(1)
            .ok_or("usage: ecc2k130_five_s3_export OUTPUT.xcnf")?,
    );
    let started = Instant::now();
    let kc = curve()?;
    let public_target = target(&kc)?;
    let encoding = encode_projected_five_s3(&kc, &public_target, 5)?;
    let setup_seconds = started.elapsed().as_secs_f64();
    let file = OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(&output_path)?;
    let mut output = BufWriter::with_capacity(1 << 20, file);
    write_dimacs_xor(&encoding.solver, &mut output)?;
    output.flush()?;
    eprintln!(
        "vars={} clauses={} xors={} setup_s={setup_seconds:.3} total_s={:.3} bytes={}",
        encoding.solver.n_vars(),
        encoding.solver.n_original_clauses(),
        encoding.solver.n_xors(),
        started.elapsed().as_secs_f64(),
        output_path.metadata()?.len()
    );
    Ok(())
}
