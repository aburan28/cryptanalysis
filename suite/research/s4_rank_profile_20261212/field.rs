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
