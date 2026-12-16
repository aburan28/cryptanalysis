//! Lower a bounded multiplicative scalar node to the integer quadratic-phase
//! request consumed by an auxiliary-prime summation backend.
mod node;

fn main() -> Result<(), &'static str> {
    let (request, expected) = node::fixture()?;
    let args: Vec<_> = std::env::args().skip(1).collect();
    if args == ["--request"] {
        println!("{}", request.request_json());
        return Ok(());
    }
    if !args.is_empty() {
        return Err("usage: zhang_query [--request]");
    }
    let result = request.replay()?;
    // The exact replay provides a zero-width enclosure for testing the
    // rounding interface before connecting an independent Gaussian backend.
    let residue = request.rounded_residue(&result.into(), &0u8.into(), &0u8.into(), &1u8.into())?;
    if residue != expected {
        return Err("lowered scalar node disagrees with direct field products");
    }
    println!(
        "Compiled scalar node matched direct field evaluation modulo {}",
        request.prime()
    );
    Ok(())
}
