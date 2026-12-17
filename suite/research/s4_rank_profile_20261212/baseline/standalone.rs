//! Reproduce the candidate on the fixed panel using only the Rust standard library.
mod evaluation;
use std::collections::BTreeMap;
type Exp = [u32; 3];
type Point = [u64; 3];
type Poly = Vec<(Vec<u32>, u64)>;
type P = BTreeMap<Exp, u64>;
fn degree(e: &[u32]) -> u32 {
    e.iter().sum()
}
mod gb {
    use std::cell::Cell;
    thread_local! { static COUNTERS:Cell<[u64;3]>=const{Cell::new([0;3])}; }
    fn charge(i: usize) {
        COUNTERS.with(|c| {
            let mut v = c.get();
            v[i] += 1;
            c.set(v)
        });
    }
    pub fn read() -> [u64; 3] {
        COUNTERS.with(|c| c.replace([0; 3]))
    }
    // Inputs are the fixed primes <= 1,000,000,007. Both sums and products fit.
    pub fn addmod(a: u64, b: u64, p: u64) -> u64 {
        charge(0);
        (a + b) % p
    }
    pub fn mulmod(a: u64, b: u64, p: u64) -> u64 {
        charge(1);
        a * b % p
    }
    pub fn invmod(a: u64, p: u64) -> u64 {
        assert_ne!(a, 0);
        charge(2);
        let mut z = 1;
        let mut v = a;
        let mut n = p - 2;
        while n != 0 {
            if n & 1 == 1 {
                z = mulmod(z, v, p);
            }
            n >>= 1;
            if n != 0 {
                v = mulmod(v, v, p);
            }
        }
        z
    }
}
use gb::{addmod, mulmod};
include!("target.rs");

fn main() {
    let mut accounts = include_str!("stages.tsv")
        .lines()
        .skip(1)
        .filter(|s| s.split('\t').nth(2) == Some("evaluation"));
    let mut panel = include_str!("results.tsv").lines().skip(1);
    for line in include_str!("fixtures.tsv").lines().skip(1) {
        let row: Vec<_> = line.split('\t').collect();
        let family = row[0];
        let p: u64 = row[1].parse().unwrap();
        let t = row[2].parse().unwrap();
        let w: usize = row[3].parse().unwrap();
        let d: Vec<u64> = row[4].split(',').map(|x| x.parse().unwrap()).collect();
        assert!(p <= 1_000_000_007 && w == d.len() && d.iter().all(|&x| x < p));
        let mut ops = 0;
        let mut check = |stage: &str| {
            let [a, m, i] = gb::read();
            assert_eq!(
                accounts.next().unwrap(),
                format!(
                    "{family}\t{w}\tevaluation\t{stage}\t{a}\t{m}\t{i}\t{}",
                    a + m
                )
            );
            ops += a + m;
        };
        let q = external(&symmetric(s4(t, p), p));
        check("target");
        let points = evaluation::filter(&d, &q, p);
        check("enumeration");
        let cols = evaluation::columns(w, &q);
        check("columns");
        let matrix = evaluation::matrix(&points, w, &cols, p);
        check("matrix");
        let (basis, visited) = evaluation::eliminate(&cols, matrix, p);
        check("eliminate_and_emit");
        let expected = std::fs::read_to_string(format!("basis/{family}-{w}.basis")).unwrap();
        assert_eq!(format!("{basis:?}\n"), expected);
        let test: Vec<_> = panel.next().unwrap().split('\t').collect();
        assert_eq!(&test[..4], &row[..4]);
        for (index, value) in [
            (5, points.len()),
            (8, cols.len()),
            (9, visited),
            (10, basis.len()),
        ] {
            assert_eq!(test[index].parse::<usize>().unwrap(), value);
        }
        assert_eq!(ops, test[12].parse::<u64>().unwrap());
        println!(
            "{family} w={w}   {} orbits   {} basis elements   {ops} operations   OK",
            points.len(),
            basis.len()
        );
    }
    assert!(accounts.next().is_none() && panel.next().is_none());
}
