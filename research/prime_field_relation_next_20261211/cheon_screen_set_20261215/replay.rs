use cryptanalysis_suite::cryptanalysis::cheon_screen_set::run_screen_set_study;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args = std::env::args().collect::<Vec<_>>();
    if args.len() != 5 || args[1] != "--input" || args[3] != "--output" {
        return Err("usage: cheon-screen-set-replay --input INPUT --output OUTPUT".into());
    }
    run_screen_set_study(&args[2], &args[4])
}
