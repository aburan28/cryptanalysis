//! Standalone, zero-dependency measurement of the distinguished-point
//! precomputation time-memory-data tradeoff on toy prime-field curves.
//!
//! This is a faithful port of `suite/src/cryptanalysis/precompute_tmd.rs`.
//! It is kept standalone (std only, its own curve arithmetic) because the
//! cryptanalysis suite lib does not currently build on main (multiple
//! unrelated modules broken by concurrent merges), so the suite-integrated
//! module cannot be exercised; this harness lets the measurement run and be
//! verified now. Every recovered discrete log is checked `[d]*G == Q` before
//! it counts.
//!
//! Law under test (van Oorschot-Wiener 1999; Bernstein-Lange 2013):
//!   online cost  A ~ min( sqrt(pi*n/2),  c * n / P )
//! P = target-independent offline walk steps.  The sqrt(n) floor is the
//! single-walk self-collision; precomputation only helps once P > sqrt(n),
//! after which A falls toward n/P and the product A*P ~ c*n.
//!
//! Controls: an empty table (baseline, must still solve at the floor) and a
//! sterile table of fabricated distinguished points (negative control, must
//! give no speedup).  Toy tier.

#![allow(clippy::manual_is_multiple_of)]

use std::collections::HashMap;
use std::fmt::Write as _;

// ----------------------------- modular arithmetic -----------------------------

#[inline]
fn mulmod(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 * b as u128) % m as u128) as u64
}
#[inline]
fn addmod(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 + b as u128) % m as u128) as u64
}
#[inline]
fn submod(a: u64, b: u64, m: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        a + m - b
    }
}
fn powmod(mut a: u64, mut e: u64, m: u64) -> u64 {
    let mut r = 1u64 % m;
    a %= m;
    while e > 0 {
        if e & 1 == 1 {
            r = mulmod(r, a, m);
        }
        a = mulmod(a, a, m);
        e >>= 1;
    }
    r
}
fn invmod(a: u64, m: u64) -> Option<u64> {
    if a % m == 0 {
        return None;
    }
    let (mut r0, mut r1) = (m as i128, (a % m) as i128);
    let (mut t0, mut t1) = (0i128, 1i128);
    while r1 != 0 {
        let q = r0 / r1;
        (r0, r1) = (r1, r0 - q * r1);
        (t0, t1) = (t1, t0 - q * t1);
    }
    if r0 != 1 {
        return None;
    }
    Some(((t0 % m as i128 + m as i128) % m as i128) as u64)
}
fn is_prime(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    for &p in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if n % p == 0 {
            return n == p;
        }
    }
    // deterministic Miller-Rabin for u64
    let mut d = n - 1;
    let mut s = 0;
    while d & 1 == 0 {
        d >>= 1;
        s += 1;
    }
    'next: for &a in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if a % n == 0 {
            continue;
        }
        let mut x = powmod(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        for _ in 0..s - 1 {
            x = mulmod(x, x, n);
            if x == n - 1 {
                continue 'next;
            }
        }
        return false;
    }
    true
}

// ----------------------------- splitmix64 RNG -----------------------------

struct Rng(u64);
impl Rng {
    fn new(seed: u64) -> Self {
        Rng(seed ^ 0x9E37_79B9_7F4A_7C15)
    }
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
    fn range(&mut self, lo: u64, hi: u64) -> u64 {
        // [lo, hi)
        lo + self.next() % (hi - lo)
    }
}

// ----------------------------- short Weierstrass EC over F_p -----------------------------

#[derive(Clone, Copy, PartialEq, Eq, Hash, Debug)]
enum Pt {
    Inf,
    Aff(u64, u64),
}

struct Curve {
    p: u64,
    a: u64,
    #[allow(dead_code)] // curve coefficient; points are generated on y^2=x^3+ax+b, not re-read in the group law
    b: u64,
    n: u64, // prime group order
    g: Pt,
}

fn ec_add(c: &Curve, p: Pt, q: Pt) -> Pt {
    match (p, q) {
        (Pt::Inf, x) | (x, Pt::Inf) => x,
        (Pt::Aff(x1, y1), Pt::Aff(x2, y2)) => {
            if x1 == x2 && (y1 + y2) % c.p == 0 {
                return Pt::Inf;
            }
            let lam = if x1 == x2 && y1 == y2 {
                // doubling
                let num = addmod(mulmod(3, mulmod(x1, x1, c.p), c.p), c.a, c.p);
                let den = invmod(mulmod(2, y1, c.p), c.p).expect("2y invertible on odd curve");
                mulmod(num, den, c.p)
            } else {
                let den = invmod(submod(x2, x1, c.p), c.p).expect("distinct x invertible");
                mulmod(submod(y2, y1, c.p), den, c.p)
            };
            let x3 = submod(submod(mulmod(lam, lam, c.p), x1, c.p), x2, c.p);
            let y3 = submod(mulmod(lam, submod(x1, x3, c.p), c.p), y1, c.p);
            Pt::Aff(x3, y3)
        }
    }
}
fn ec_mul(c: &Curve, mut k: u64, mut pt: Pt) -> Pt {
    let mut acc = Pt::Inf;
    while k > 0 {
        if k & 1 == 1 {
            acc = ec_add(c, acc, pt);
        }
        pt = ec_add(c, pt, pt);
        k >>= 1;
    }
    acc
}

/// Deterministically find a prime-order (cofactor 1), non-anomalous toy curve.
fn generate_curve(bits: u32, seed: u64) -> Curve {
    let mut rng = Rng::new(seed ^ 0xC0FF_EE00_1234_5678);
    let lo = 1u64 << (bits - 1);
    let hi = 1u64 << bits;
    loop {
        // a prime p in [lo, hi) with p = 3 (mod 4) so sqrt is a^((p+1)/4)
        let mut p = rng.range(lo, hi) | 3;
        while !(p % 4 == 3 && is_prime(p)) {
            p += 4;
            if p >= hi {
                p = lo | 3;
            }
        }
        for _ in 0..64 {
            let a = rng.range(1, p);
            let b = rng.range(1, p);
            // 4a^3 + 27b^2 != 0
            let disc = addmod(
                mulmod(4, mulmod(mulmod(a, a, p), a, p), p),
                mulmod(27, mulmod(b, b, p), p),
                p,
            );
            if disc == 0 {
                continue;
            }
            // point count via sum of Legendre symbols: #E = p + 1 + sum chi(x^3+ax+b)
            let mut acc = 0i128;
            for x in 0..p {
                let f = addmod(
                    addmod(mulmod(mulmod(x, x, p), x, p), mulmod(a, x, p), p),
                    b,
                    p,
                );
                if f == 0 {
                    continue;
                }
                let chi = powmod(f, (p - 1) / 2, p);
                acc += if chi == 1 { 1 } else { -1 };
            }
            let order = (p as i128 + 1 + acc) as u64;
            if order == p {
                continue; // anomalous: skip (Smart's attack is polynomial)
            }
            if !is_prime(order) {
                continue; // want cofactor 1 so every point has prime order
            }
            // a generator: any affine point
            let mut gx = rng.range(0, p);
            let g = loop {
                let f = addmod(
                    addmod(mulmod(mulmod(gx, gx, p), gx, p), mulmod(a, gx, p), p),
                    b,
                    p,
                );
                if f == 0 {
                    gx = (gx + 1) % p;
                    continue;
                }
                if powmod(f, (p - 1) / 2, p) == 1 {
                    let gy = powmod(f, (p + 1) / 4, p); // p = 3 mod 4 => sqrt by this; verify below
                    if mulmod(gy, gy, p) == f {
                        break Pt::Aff(gx, gy);
                    }
                }
                gx = (gx + 1) % p;
            };
            let c = Curve { p, a, b, n: order, g };
            // sanity: n*G == O
            assert_eq!(ec_mul(&c, c.n, c.g), Pt::Inf, "generator order check");
            return c;
        }
    }
}

// ----------------------------- the DP precomputation walk -----------------------------

#[inline]
fn partition(x: u64) -> usize {
    let mut z = x.wrapping_mul(0x9E37_79B9_7F4A_7C15);
    z ^= z >> 30;
    (z as usize) & 31
}
#[inline]
fn is_dp(x: u64, dp_bits: u32) -> bool {
    dp_bits == 0 || x & ((1u64 << dp_bits) - 1) == 0
}
#[inline]
fn xof(p: Pt) -> u64 {
    match p {
        Pt::Inf => u64::MAX,
        Pt::Aff(x, _) => x,
    }
}
#[inline]
fn yof(p: Pt) -> u64 {
    match p {
        Pt::Inf => u64::MAX,
        Pt::Aff(_, y) => y,
    }
}

struct Jumps {
    pts: Vec<Pt>,
    coeffs: Vec<u64>,
}
fn build_jumps(c: &Curve, seed: u64) -> Jumps {
    let mut rng = Rng::new(seed ^ 0x4A55_4D50_5442_4C21);
    let mut pts = Vec::with_capacity(32);
    let mut coeffs = Vec::with_capacity(32);
    for _ in 0..32 {
        let u = rng.range(1, c.n);
        pts.push(ec_mul(c, u, c.g));
        coeffs.push(u);
    }
    Jumps { pts, coeffs }
}
#[inline]
fn step(c: &Curve, j: &Jumps, pt: Pt, a: u64) -> (Pt, u64) {
    let idx = partition(xof(pt));
    (ec_add(c, pt, j.pts[idx]), addmod(a, j.coeffs[idx], c.n))
}

#[derive(Clone, Copy)]
struct Entry {
    a: u64,
    b: u64,
    y: u64,
}

/// Build a target-independent offline table of `target_dps` distinct DPs.
fn build_table(
    c: &Curve,
    j: &Jumps,
    dp_bits: u32,
    target_dps: usize,
    seed: u64,
) -> (HashMap<u64, Entry>, u64) {
    let mut map: HashMap<u64, Entry> = HashMap::new();
    let mut steps = 0u64;
    if target_dps == 0 {
        return (map, 0);
    }
    let mut rng = Rng::new(seed ^ 0x0FF1_1EE5_0FF1_1EE5);
    let cap = 50u64 << dp_bits; // bound a segment; a DP is expected every 2^dp_bits steps
    let maxsteps = c.n.saturating_mul(8).max(1 << 20);
    // van Oorschot-Wiener segments: seed a*G, walk to a DP, store it, reseed.
    while map.len() < target_dps && steps < maxsteps {
        let mut a = rng.range(1, c.n);
        let mut pt = ec_mul(c, a, c.g);
        let mut seg = 0u64;
        loop {
            let (np, na) = step(c, j, pt, a);
            pt = np;
            a = na;
            steps += 1;
            seg += 1;
            if matches!(pt, Pt::Inf) || seg > cap {
                break; // abandon this segment, reseed
            }
            if is_dp(xof(pt), dp_bits) {
                map.entry(xof(pt)).or_insert(Entry { a, b: 0, y: yof(pt) });
                break;
            }
        }
    }
    (map, steps)
}

/// A sterile table: fabricated DPs that are not real G-multiples.
fn sterile_table(c: &Curve, dp_bits: u32, size: usize, seed: u64) -> HashMap<u64, Entry> {
    let mut map: HashMap<u64, Entry> = HashMap::new();
    let mut rng = Rng::new(seed ^ 0x5737_5465_7269_6C65);
    let mask = if dp_bits == 0 { 0 } else { (1u64 << dp_bits) - 1 };
    while map.len() < size {
        let x = (rng.range(0, c.p)) & !mask;
        map.insert(
            x,
            Entry {
                a: rng.range(0, c.n),
                b: 0,
                y: rng.range(0, c.p),
            },
        );
    }
    map
}

fn solve(n: u64, here: &Entry, other: &Entry) -> Option<u64> {
    let (num, den) = if here.y == other.y {
        (submod(other.a, here.a, n), submod(here.b, other.b, n))
    } else {
        (submod(0, addmod(here.a, other.a, n), n), addmod(here.b, other.b, n))
    };
    let inv = invmod(den, n)?;
    Some(mulmod(num, inv, n))
}

/// Solve one target online by van Oorschot-Wiener segments: each segment is a
/// fresh seed `a*G + b*Q` walked to its next distinguished point, then the DP is
/// checked against the offline table (its entries have `b = 0`, so a hit solves)
/// and against the history of earlier segments (whose `b` differ, so a repeat DP
/// also solves). Reseeding each segment with a new `b` is what lets a repeat DP
/// carry information -- a single continuous walk with constant `b` could not.
/// `steps` is the total group operations. Returns
/// (recovered, verified, steps, hit_table).
fn online_solve(
    c: &Curve,
    j: &Jumps,
    table: &HashMap<u64, Entry>,
    q: Pt,
    dp_bits: u32,
    seed: u64,
) -> (Option<u64>, bool, u64, bool) {
    let n = c.n;
    let mut rng = Rng::new(seed ^ 0x6F6E_6C69_6E65_5F71);
    let mut seen: HashMap<u64, Entry> = HashMap::new();
    let cap = 50u64 << dp_bits;
    let mut steps = 0u64;
    let maxsteps = (64.0 * (std::f64::consts::PI * n as f64 / 2.0).sqrt()) as u64 + 1_000_000;
    while steps < maxsteps {
        let (mut a, b) = (rng.range(1, n), rng.range(1, n));
        let mut pt = ec_add(c, ec_mul(c, a, c.g), ec_mul(c, b, q));
        let mut seg = 0u64;
        loop {
            let (np, na) = step(c, j, pt, a);
            pt = np;
            a = na;
            steps += 1;
            seg += 1;
            if matches!(pt, Pt::Inf) || seg > cap {
                break; // abandon this segment, reseed
            }
            if !is_dp(xof(pt), dp_bits) {
                continue;
            }
            let here = Entry { a, b, y: yof(pt) };
            for (opt, from_table) in [(table.get(&xof(pt)), true), (seen.get(&xof(pt)), false)] {
                if let Some(other) = opt {
                    if let Some(d) = solve(n, &here, other) {
                        if ec_mul(c, d, c.g) == q {
                            return (Some(d), true, steps, from_table);
                        }
                    }
                }
            }
            seen.entry(xof(pt)).or_insert(here);
            break; // segment ended at its DP, reseed
        }
    }
    (None, false, steps, false)
}

// ----------------------------- bootstrap CI -----------------------------

fn mean(v: &[u64]) -> f64 {
    v.iter().map(|&x| x as f64).sum::<f64>() / v.len() as f64
}
fn bootstrap_ci(v: &[u64], resamples: usize, seed: u64) -> (f64, f64, f64) {
    let m = mean(v);
    if v.len() < 2 {
        return (m, m, m);
    }
    let mut rng = Rng::new(seed ^ 0xB007_5712_4150_0000);
    let mut means: Vec<f64> = (0..resamples)
        .map(|_| {
            let s: f64 = (0..v.len())
                .map(|_| v[(rng.next() as usize) % v.len()] as f64)
                .sum();
            s / v.len() as f64
        })
        .collect();
    means.sort_by(|x, y| x.partial_cmp(y).unwrap());
    let lo = means[(0.025 * resamples as f64) as usize];
    let hi = means[((0.975 * resamples as f64) as usize).min(resamples - 1)];
    (m, lo, hi)
}

// ----------------------------- driver -----------------------------

fn jnum(s: &mut String, k: &str, v: String, last: bool) {
    write!(s, "\"{}\":{}{}", k, v, if last { "" } else { "," }).unwrap();
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let mut out_path = "results.json".to_string();
    let mut i = 1;
    while i < args.len() {
        if args[i] == "--out" && i + 1 < args.len() {
            out_path = args[i + 1].clone();
            i += 1;
        }
        i += 1;
    }

    // Frozen configuration (mirrors suite TmdConfig). Three independent toy
    // curves; at each, sweep the offline table size and measure per-target
    // online cost with a bootstrap CI.
    let bits = 20u32;
    let dp_bits = 4u32;
    let targets = 32usize;
    let table_sweep = [16usize, 64, 256, 1024, 4096];
    let curve_seeds = [20_261_226u64, 777_000_001, 424_242_424];

    let mut out = String::new();
    out.push('{');
    jnum(
        &mut out,
        "schema",
        "\"precompute-tmd-raw/v1\"".into(),
        false,
    );
    jnum(&mut out, "bits", bits.to_string(), false);
    jnum(&mut out, "dp_bits", dp_bits.to_string(), false);
    jnum(&mut out, "targets_per_row", targets.to_string(), false);
    out.push_str("\"curves\":[");

    let mut all_verified = true;
    let mut floor_ratio_min = f64::MAX;
    let mut best_speedup = 0.0f64;

    for (ci, &cseed) in curve_seeds.iter().enumerate() {
        let c = generate_curve(bits, cseed);
        let jmp = build_jumps(&c, cseed);
        let floor = (std::f64::consts::PI * c.n as f64 / 2.0).sqrt();
        if ci > 0 {
            out.push(',');
        }
        out.push('{');
        jnum(&mut out, "p", c.p.to_string(), false);
        jnum(&mut out, "n", c.n.to_string(), false);
        jnum(&mut out, "sqrt_floor", format!("{:.3}", floor), false);
        out.push_str("\"rows\":[");

        // Plant the target set once; reuse across the matched-rho floor and
        // every precompute row so each comparison is on identical inputs.
        let ds: Vec<u64> = (0..targets)
            .map(|t| Rng::new(cseed ^ 0xDEAD_0000 ^ t as u64).range(1, c.n))
            .collect();
        let qs: Vec<Pt> = ds.iter().map(|&d| ec_mul(&c, d, c.g)).collect();

        // Baseline: a matched multi-walker rho with NO precomputation. Its mean
        // is the empirical sqrt(n) floor the precomputation must beat.
        let empty: HashMap<u64, Entry> = HashMap::new();
        let mut rho = Vec::with_capacity(targets);
        for t in 0..targets {
            let (d, v, s, _) =
                online_solve(&c, &jmp, &empty, qs[t], dp_bits, cseed ^ 0xF100 ^ t as u64);
            if !(v && d == Some(ds[t])) { eprintln!("RHO fail c={} t={} d={:?} want={} steps={}", ci, t, d, ds[t], s); all_verified=false; }
            rho.push(s);
        }
        let (rho_m, rho_lo, rho_hi) = bootstrap_ci(&rho, 2000, cseed ^ 0x5151);

        for (ri, &w) in table_sweep.iter().enumerate() {
            let (table, p_steps) = build_table(&c, &jmp, dp_bits, w, cseed ^ (ri as u64 + 1));
            let sterile = sterile_table(&c, dp_bits, table.len(), cseed ^ 0xA5A5 ^ ri as u64);
            let mut online = Vec::with_capacity(targets);
            let mut control = Vec::with_capacity(targets);
            let mut hits = 0usize;
            for t in 0..targets {
                let tseed = cseed ^ 0xB0B0 ^ ((ri as u64) << 24) ^ t as u64;
                // precompute arm: ONE walker, the real offline table is its partner
                let (dr, vr, sr, ht) = online_solve(&c, &jmp, &table, qs[t], dp_bits, tseed);
                // negative control: multi-walker rho with a same-size *bogus* table
                let (dc, vc, sc, _) =
                    online_solve(&c, &jmp, &sterile, qs[t], dp_bits, tseed);
                if !(vr && dr == Some(ds[t])) { eprintln!("PRE fail c={} W={} t={} dr={:?} want={} steps={} hit={}", ci, w, t, dr, ds[t], sr, ht); all_verified=false; }
                if !(vc && dc == Some(ds[t])) { eprintln!("CTRL fail c={} W={} t={} dc={:?} want={} steps={}", ci, w, t, dc, ds[t], sc); all_verified=false; }
                if ht {
                    hits += 1;
                }
                online.push(sr);
                control.push(sc);
            }
            let (om, olo, ohi) = bootstrap_ci(&online, 2000, cseed ^ ri as u64);
            let (cm, clo, chi) = bootstrap_ci(&control, 2000, cseed ^ 0x99 ^ ri as u64);
            let ap_over_n = om * p_steps as f64 / c.n as f64;
            let speedup = if om > 0.0 { rho_m / om } else { 0.0 };
            best_speedup = best_speedup.max(speedup);
            floor_ratio_min = floor_ratio_min.min(om / floor);
            if ri > 0 {
                out.push(',');
            }
            out.push('{');
            jnum(&mut out, "target_dps", w.to_string(), false);
            jnum(&mut out, "table_size", table.len().to_string(), false);
            jnum(&mut out, "precompute_steps", p_steps.to_string(), false);
            jnum(&mut out, "online_mean", format!("{:.2}", om), false);
            jnum(&mut out, "online_ci_lo", format!("{:.2}", olo), false);
            jnum(&mut out, "online_ci_hi", format!("{:.2}", ohi), false);
            jnum(&mut out, "control_mean", format!("{:.2}", cm), false);
            jnum(&mut out, "control_ci_lo", format!("{:.2}", clo), false);
            jnum(&mut out, "control_ci_hi", format!("{:.2}", chi), false);
            jnum(&mut out, "table_hit_rate", format!("{:.3}", hits as f64 / targets as f64), false);
            jnum(&mut out, "a_times_p_over_n", format!("{:.4}", ap_over_n), false);
            jnum(&mut out, "speedup_vs_matched_rho", format!("{:.3}", speedup), true);
            out.push('}');
        }
        out.push_str("],");
        jnum(&mut out, "matched_rho_mean", format!("{:.2}", rho_m), false);
        jnum(&mut out, "matched_rho_ci_lo", format!("{:.2}", rho_lo), false);
        jnum(&mut out, "matched_rho_ci_hi", format!("{:.2}", rho_hi), true);
        out.push('}');
    }
    out.push_str("],");
    jnum(&mut out, "all_verified", all_verified.to_string(), false);
    jnum(&mut out, "min_full_table_floor_ratio", format!("{:.4}", floor_ratio_min), false);
    jnum(&mut out, "max_speedup_vs_baseline", format!("{:.3}", best_speedup), true);
    out.push('}');

    std::fs::write(&out_path, &out).expect("write results");
    println!(
        "precompute-tmd: all_verified={} min_floor_ratio={:.4} max_speedup={:.3} -> {}",
        all_verified, floor_ratio_min, best_speedup, out_path
    );
    if !all_verified {
        std::process::exit(2);
    }
}
