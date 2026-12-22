use cryptanalysis_suite::cryptanalysis::m6_collision_tree::{
    curve_candidates, run_audit, run_candidate, CandidateRun, Curve,
};

fn parse(s: &str) -> u64 {
    s.parse().expect("decimal integer argument")
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let output = match args.get(1).map(String::as_str) {
        Some("curves") if args.len() == 4 => serde_json::to_string_pretty(&curve_candidates(
            parse(&args[2]),
            parse(&args[3]) as usize,
        )),
        Some("candidate") if args.len() == 6 => {
            let c = Curve {
                p: parse(&args[2]),
                a: parse(&args[3]),
                b: parse(&args[4]),
                r: parse(&args[5]),
            };
            serde_json::to_string_pretty(&run_candidate(c))
        }
        Some("audit") if args.len() == 3 => {
            let input = std::fs::read_to_string(&args[2]).expect("candidate JSON");
            let candidate: CandidateRun = serde_json::from_str(&input).expect("candidate schema");
            serde_json::to_string_pretty(&run_audit(&candidate))
        }
        _ => panic!(
            "usage: m6_collision_tree curves P COUNT | candidate P A B R | audit CANDIDATE.json"
        ),
    }
    .expect("serialize result");
    println!("{output}");
}
