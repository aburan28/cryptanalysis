// Usage: orbit PRIME MODULUS_LOW_DIGITS NODES SYMMETRIC_TERMS
include!("algebra.rs");
fn main() {
    let args: Vec<_> = std::env::args().collect();
    assert_eq!(
        args.len(),
        5,
        "expected prime, modulus tail, nodes and polynomial"
    );
    let list = |s: &str| {
        s.split(',')
            .map(|x| x.parse::<usize>().unwrap())
            .collect::<Vec<_>>()
    };
    let f = Field::new(args[1].parse().unwrap(), &list(&args[2]));
    let nodes = list(&args[3])
        .into_iter()
        .map(|x| u8::try_from(x).unwrap())
        .collect();
    let mut q = Poly::new();
    if args[4] != "0" {
        for tok in args[4].split(';') {
            let a = list(tok);
            assert_eq!(a.len(), 4);
            let e = [a[0], a[1], a[2]];
            assert!(e.iter().all(|&i| i <= usize::MAX - 3));
            for p in PERMS {
                let m = p.map(|i| e[i]);
                let x = u8::try_from(a[3]).unwrap();
                assert!(
                    q.insert(m, x).is_none_or(|v| v == x),
                    "conflicting orbit terms"
                )
            }
        }
    }
    let table = Family::new(&f, q).construct(nodes);
    println!(
        "dimension {} rank {} slots {} rows {}",
        table.n,
        table.k,
        table.map.len(),
        table.rhs.len()
    );
    println!("basis {:?}", table.basis);
    for r in table.map {
        println!("map {r:?}")
    }
    for r in table.rhs {
        println!("rhs {r:?}")
    }
}
