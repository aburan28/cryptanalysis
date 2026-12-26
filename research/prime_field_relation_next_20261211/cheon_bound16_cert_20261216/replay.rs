use cryptanalysis_suite::cryptanalysis::cheon_bound16_cert::run_bound16_cert_study;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args = std::env::args().collect::<Vec<_>>();
    if args.len() != 5 || args[1] != "--input" || args[3] != "--output" {
        return Err("usage: cheon-bound16-cert-replay --input INPUT --output OUTPUT".into());
    }
    run_bound16_cert_study(&args[2], &args[4])
}