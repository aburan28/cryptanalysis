use cryptanalysis_suite::cryptanalysis::numberfield_neron::run_frozen_certificate;

fn main() {
    match run_frozen_certificate().and_then(|certificate| {
        serde_json::to_string_pretty(&certificate).map_err(|error| error.to_string())
    }) {
        Ok(report) => println!("{report}"),
        Err(error) => {
            eprintln!("number-field Néron certificate failed: {error}");
            std::process::exit(1);
        }
    }
}
