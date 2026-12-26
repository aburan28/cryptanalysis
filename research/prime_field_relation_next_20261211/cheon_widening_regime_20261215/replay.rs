use cryptanalysis_suite::cryptanalysis::cheon_widening_regime::run_widening_regime_study;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args = std::env::args().collect::<Vec<_>>();
    if args.len() != 5 || args[1] != "--input" || args[3] != "--output" {
        return Err("usage: cheon-widening-regime-replay --input INPUT --output OUTPUT".into());
    }
    run_widening_regime_study(&args[2], &args[4])
}