#[path = "../src/cryptanalysis/m6_hashed_btn.rs"]
mod m6_hashed_btn;

use m6_hashed_btn::curve_candidates;

fn main() {
    let args: Vec<String> = std::env::args().collect();
    assert!(args.len() == 4 && args[1] == "curves", "usage: m6_hashed_btn curves P SEED");
    let p = args[2].parse().expect("p");
    let seed = args[3].parse().expect("seed");
    println!("index\tp\ta\tb\torder");
    for c in curve_candidates(p, seed, 256) {
        println!("{}\t{}\t{}\t{}\t{}", c.index, c.p, c.a, c.b, c.order);
    }
}
