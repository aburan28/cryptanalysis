use genus2_9_ic_leads::probes::{run, run_all, IDS};

fn main() {
    let args: Vec<_> = std::env::args().skip(1).collect();
    if args.len() == 1 && args[0] == "--list" {
        for id in IDS {
            println!("{id}");
        }
        return;
    }
    let results = if args.is_empty() || (args.len() == 1 && args[0] == "--all") {
        run_all()
    } else if args.len() == 1 {
        run(&args[0]).map(|result| vec![result])
    } else {
        eprintln!("usage: genus-ic-leads [--list|--all|G2-M..G9-C]");
        std::process::exit(2);
    };
    match results {
        Ok(results) => {
            for result in results {
                println!("{}\t{}", result.id, result.diagnostic);
                println!("{}\tBLOCKER: {}", result.id, result.blocker);
            }
        }
        Err(error) => {
            eprintln!("probe failed: {error}");
            std::process::exit(1);
        }
    }
}
