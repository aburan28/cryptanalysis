//! General table-arity relation finder: table of A-sums, probe single points,
//! so t = A+1 and `cand/rel = c p / b^A`.
//!
//! Written to reach the arity that carries the p^{1/4} row of the family:
//! time p^{2/(A+1)} = p^{1/4} needs A = 7, at memory p^{A/(A+1)} = p^{7/8}.
//! At k=32 the balanced size is b = (c p)^{1/8} ~ 50, i.e. ~7.8e11 table
//! entries, so only the counting law and the end-to-end solve are measurable
//! here, not the balanced configuration.
//!
//! Table is a sorted (key, [u32;7]) array. Only the first A index slots are
//! used; the rest hold u32::MAX so a row is always 5..=7 indices.
//!
//! Usage: aA P Px Py Qx Qy B MAX_RELATIONS A [MAX_ATTEMPTS]

use std::time::Instant;

const A_CURVE: u128 = 0;
const BC: u128 = 7;

#[inline]
fn add(a: u128, b: u128, p: u128) -> u128 {
    let s = (a % p) + (b % p);
    if s >= p { s - p } else { s }
}
#[inline]
fn sub(a: u128, b: u128, p: u128) -> u128 {
    add(a % p, p - (b % p), p)
}
#[inline]
fn mul(a: u128, b: u128, p: u128) -> u128 {
    (a % p) * (b % p) % p
}
fn powm(mut b: u128, mut e: u128, p: u128) -> u128 {
    let mut r = 1u128;
    b %= p;
    while e > 0 {
        if e & 1 == 1 { r = r * b % p; }
        b = b * b % p;
        e >>= 1;
    }
    r
}
fn inv(a: u128, p: u128) -> u128 { powm(a % p, p - 2, p) }

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
struct Pt { x: u128, y: u128 }

fn add_pt(p1: Option<Pt>, p2: Option<Pt>, p: u128) -> Option<Pt> {
    match (p1, p2) {
        (None, _) => p2,
        (_, None) => p1,
        (Some(a), Some(b)) => {
            if a.x == b.x && add(a.y, b.y, p) == 0 { return None; }
            let lam = if a.x == b.x && a.y == b.y {
                mul(add(mul(3, mul(a.x, a.x, p), p), A_CURVE, p), inv(mul(2, a.y, p), p), p)
            } else {
                mul(sub(b.y, a.y, p), inv(sub(b.x, a.x, p), p), p)
            };
            let x3 = sub(mul(lam, lam, p), add(a.x, b.x, p), p);
            let y3 = sub(mul(lam, sub(a.x, x3, p), p), a.y, p);
            Some(Pt { x: x3, y: y3 })
        }
    }
}

fn on_curve(q: Pt, p: u128) -> bool {
    mul(q.y, q.y, p) == add(mul(mul(q.x, q.x, p), q.x, p), BC, p)
}

fn sqrt_mod(a: u128, p: u128) -> Option<u128> {
    let a = a % p;
    if a == 0 { return Some(0); }
    if powm(a, (p - 1) / 2, p) != 1 { return None; }
    let mut q = p - 1;
    let mut s = 0u32;
    while q % 2 == 0 { q /= 2; s += 1; }
    let mut z = 2u128;
    while powm(z, (p - 1) / 2, p) != p - 1 { z += 1; }
    let mut m = s;
    let mut c = powm(z, q, p);
    let mut t = powm(a, q, p);
    let mut r = powm(a, (q + 1) / 2, p);
    while t != 1 {
        let mut i = 0u32;
        let mut t2 = t;
        while t2 != 1 { t2 = mul(t2, t2, p); i += 1; }
        assert!(i < m, "tonelli-shanks invariant");
        let mut bb = c;
        for _ in 0..(m - i - 1) { bb = mul(bb, bb, p); }
        m = i;
        c = mul(bb, bb, p);
        t = mul(t, c, p);
        r = mul(r, bb, p);
    }
    Some(r)
}

#[inline]
fn key(x: u128, y: u128) -> u64 {
    (x as u64)
        .wrapping_mul(0x9E37_79B9_7F4A_7C15)
        .wrapping_add((y as u64).rotate_left(29))
        .wrapping_mul(0xBF58_476D_1CE4_E5B9)
}

fn factor_base(p: u128, b: usize) -> Vec<Pt> {
    let mut fb = Vec::with_capacity(b);
    let mut x = 0u128;
    while fb.len() < b {
        let rhs = add(mul(mul(x, x, p), x, p), BC, p);
        if let Some(y) = sqrt_mod(rhs, p) {
            let y = y.min(p - y);
            fb.push(Pt { x, y });
        }
        x += 1;
        assert!(x < p, "factor-base scan exhausted");
    }
    fb
}

/// Enumerate unordered A-subsets depth-first, emitting the sum and its indices.
fn build_sums(
    table: &mut Vec<(u64, [u32; 7])>,
    fb: &[Pt],
    p: u128,
    arity: usize,
    total: usize,
    start: usize,
    mask: u64,
    acc: Option<Pt>,
    idx: &mut [u32; 7],
) {
    if arity == 0 {
        if let Some(s) = acc {
            let kk0 = key(s.x, s.y);
            if kk0 & mask == 0 { table.push((kk0, *idx)); }
        }
        return;
    }
    for i in start..fb.len() {
        idx[total - arity] = i as u32;
        if let Some(n) = add_pt(acc, Some(fb[i]), p) {
            build_sums(table, fb, p, arity - 1, total, i + 1, mask, Some(n), idx);
        }
    }
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    if args.len() < 8 {
        eprintln!("usage: aA P Px Py Qx Qy B MAX_RELATIONS A [MAX_ATTEMPTS]");
        std::process::exit(2);
    }
    let p: u128 = args[0].parse().expect("p");
    let pp = Pt { x: args[1].parse().expect("Px"), y: args[2].parse().expect("Py") };
    let qq = Pt { x: args[3].parse().expect("Qx"), y: args[4].parse().expect("Qy") };
    let b: usize = args[5].parse().expect("B");
    let max_rel: usize = args[6].parse().expect("MAX_RELATIONS");
    let arity: usize = args[7].parse().expect("A");
    let max_attempts: u128 = if args.len() > 8 {
        args[8].parse().expect("MAX_ATTEMPTS")
    } else {
        20_000_000_000
    };
    assert!((2..=7).contains(&arity), "arity 2..=7");

    assert!(p < (1u128 << 63), "arithmetic domain");
    assert!(on_curve(pp, p) && on_curve(qq, p), "P,Q off curve");

    let t0 = Instant::now();
    let fb = factor_base(p, b);
    let mut table: Vec<(u64, [u32; 7])> = Vec::new();
    let mut idx = [u32::MAX; 7];
    let keep_bits: u32 = if args.len() > 9 { args[9].parse().expect("KEEP_BITS") } else { 0 };
    let mask: u64 = if keep_bits == 0 { 0 } else { (1u64 << keep_bits) - 1 };
    build_sums(&mut table, &fb, p, arity, arity, 0, mask, None, &mut idx);
    table.sort_unstable_by_key(|e| e.0);
    let ntab = table.len();
    let build = t0.elapsed().as_secs_f64();
    eprintln!("table: {} {}-sums, {:.2}s, {:.0} MB", ntab, arity, build, ntab as f64 * 40.0 / 1e6);

    let mut rel = 0usize;
    let mut attempts: u128 = 0;
    let mut candidates: u128 = 0;
    let mut verified = 0usize;
    let mut rows: Vec<(u128, Vec<u32>)> = Vec::new();
    let mut cur = Some(qq);
    let mut d = vec![0u128; b];
    let mut pref = vec![0u128; b + 1];
    let mut dinv = vec![0u128; b];
    let t1 = Instant::now();

    while rel < max_rel && attempts < max_attempts {
        let r = cur.expect("walk hit infinity");
        let mut acc = 1u128;
        pref[0] = 1;
        for i in 0..b {
            d[i] = sub(r.x, fb[i].x, p);
            if d[i] != 0 { acc = mul(acc, d[i], p); }
            pref[i + 1] = acc;
        }
        let mut inv_all = inv(acc, p);
        for i in (0..b).rev() {
            if d[i] == 0 { dinv[i] = 0; continue; }
            dinv[i] = mul(inv_all, pref[i], p);
            inv_all = mul(inv_all, d[i], p);
        }
        for i in 0..b {
            candidates += 1;
            if d[i] == 0 { continue; }
            let s = fb[i];
            let lam = mul(add(r.y, s.y, p), dinv[i], p);
            let x3 = sub(mul(lam, lam, p), add(r.x, s.x, p), p);
            let y3 = sub(mul(lam, sub(r.x, x3, p), p), r.y, p);
            let kk = key(x3, y3);
            let lo = table.partition_point(|e| e.0 < kk);
            let hi = table.partition_point(|e| e.0 <= kk);
            if lo == hi { continue; }
            for e in &table[lo..hi] {
                let mut sum = None;
                for &j in e.1.iter().take(arity) {
                    sum = add_pt(sum, Some(fb[j as usize]), p);
                }
                if add_pt(sum, Some(s), p) == Some(r) {
                    let mut row: Vec<u32> = e.1.iter().take(arity).cloned().collect();
                    row.push(i as u32);
                    rows.push((attempts, row));
                    rel += 1;
                    verified += 1;
                    if rel >= max_rel { break; }
                }
            }
            if rel >= max_rel { break; }
        }
        attempts += 1;
        if attempts % 5000 == 0 {
            eprintln!("progress: att={} rel={} cand={} ({:.1}s)", attempts, rel, candidates, t1.elapsed().as_secs_f64());
        }
        cur = add_pt(Some(r), Some(pp), p);
        if cur.is_none() { cur = Some(qq); }
    }
    let walk = t1.elapsed().as_secs_f64();
    let total = t0.elapsed().as_secs_f64();
    let rf = rel.max(1) as f64;

    println!("{}", serde_json::json!({
        "a": arity, "t": arity + 1,
        "p": p.to_string(), "B": b,
        "table_entries": ntab, "keep_bits": keep_bits,
        "relations": rel, "verified": verified,
        "attempts": attempts as u64, "candidates": candidates as u64,
        "att_per_rel": attempts as f64 / rf,
        "cand_per_rel": candidates as f64 / rf,
        "cand_per_attempt": candidates as f64 / attempts.max(1) as f64,
        "c": candidates as f64 / rf * (b as f64).powi(arity as i32) / p as f64,
        "table_seconds": build, "walk_seconds": walk, "seconds": total,
        "s_per_rel": if rel == 0 { f64::INFINITY } else { total / rel as f64 },
        "rows": rows.iter().map(|(s,i)| serde_json::json!([s, i])).collect::<Vec<_>>(),
    }));
}
