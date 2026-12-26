#[path = "../src/cryptanalysis/m6_hashed_btn.rs"]
mod m6_hashed_btn;

use m6_hashed_btn::{audit, curve_candidates, screen, Curve};

fn main() {
    let args: Vec<String> = std::env::args().collect();
    match (args.get(1).map(String::as_str), args.len()) {
        (Some("curves"), 4) => {
            let p = args[2].parse().expect("p");
            let seed = args[3].parse().expect("seed");
            println!("index\tp\ta\tb\torder");
            for c in curve_candidates(p, seed, 256) {
                println!("{}\t{}\t{}\t{}\t{}", c.index, c.p, c.a, c.b, c.order);
            }
        }
        (Some("screen"), 8) => {
            let c = Curve { p: args[2].parse().unwrap(), a: args[3].parse().unwrap(),
                b: args[4].parse().unwrap(), r: args[5].parse().unwrap() };
            let h = args[6].parse().unwrap();
            let manifest = std::fs::read_to_string(&args[7]).expect("manifest");
            for row in screen(c,h,&manifest) { println!("{row}"); }
        }
        (Some("audit"), 9) => {
            let c = Curve { p: args[2].parse().unwrap(), a: args[3].parse().unwrap(),
                b: args[4].parse().unwrap(), r: args[5].parse().unwrap() };
            let h = args[6].parse().unwrap();
            let manifest = std::fs::read_to_string(&args[7]).expect("manifest");
            let candidate = std::fs::read_to_string(&args[8]).expect("candidate");
            for row in audit(c,h,&manifest,&candidate) { println!("{row}"); }
        }
        _ => panic!("usage: m6_hashed_btn curves P SEED | screen P A B R H MANIFEST | audit P A B R H MANIFEST CANDIDATE"),
    }
}
