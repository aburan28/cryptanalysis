//! m=4 index-calculus relation finder (prime-field ECDLP).
//!
//! Four factor-base points summing to a walked point R = Q + [t]P, found by a
//! 2+2 meet-in-the-middle: build the pair table {P_i + P_j}, then for each R
//! enumerate pairs (i,j) and test R - (P_i+P_j) for membership.
//!
//! Per attempt the candidate differences R - (P_i+P_j) share the walked
//! point, so their denominators are batch-inverted (Montgomery's trick): one
//! modular inversion per attempt instead of one per candidate.
//!
//! This is the backend the frozen stride-24 `ic-decompose` refuses to be
//! (it answers m=4 with `status: "error"`), so the quantities the t=4 balance
//! p^{2/(t+1)} = p^{2/5} depends on -- attempts per relation, candidates per
//! relation, and their growth in the factor-base size b -- can be measured
//! instead of assumed.
//!
//! Usage: m4-backend P Px Py Qx Qy B MAX_RELATIONS

use std::collections::HashMap;
use std::time::Instant;

const A: u128 = 0; // y^2 = x^3 + 7 (the ladder's curve)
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

fn add_pt(P: Option<Pt>, Q: Option<Pt>, p: u128) -> Option<Pt> {
    match (P, Q) {
        (None, _) => Q,
        (_, None) => P,
        (Some(a), Some(b)) => {
            if a.x == b.x && add(a.y, b.y, p) == 0 { return None; }
            let lam = if a.x == b.x && a.y == b.y {
                mul(add(mul(3, mul(a.x, a.x, p), p), A, p), inv(mul(2, a.y, p), p), p)
            } else {
                mul(sub(b.y, a.y, p), inv(sub(b.x, a.x, p), p), p)
            };
            let x3 = sub(mul(lam, lam, p), add(a.x, b.x, p), p);
            let y3 = sub(mul(lam, sub(a.x, x3, p), p), a.y, p);
            Some(Pt { x: x3, y: y3 })
        }
    }
}

fn on_curve(P: Pt, p: u128) -> bool {
    mul(P.y, P.y, p) == add(mul(mul(P.x, P.x, p), P.x, p), BC, p)
}

#[inline]
fn key(x: u128, y: u128) -> u64 {
    let x = x as u64;
    let y = y as u64;
    (x.wrapping_mul(0x9E37_79B9_7F4A_7C15) ^ y.rotate_left(32))
        .wrapping_mul(0xBF58_476D_1CE4_E5B9)
}

/// Tonelli–Shanks. The k=32 rung has p = 4294966177 ≡ 1 (mod 4), so the
/// rhs^((p+1)/4) shortcut is invalid there and a full solver is required.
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
        let mut bb = c;
        for _ in 0..(m - i - 1) { bb = mul(bb, bb, p); }
        m = i;
        c = mul(bb, bb, p);
        t = mul(t, c, p);
        r = mul(r, bb, p);
    }
    Some(r)
}

/// Factor base: the b points with the smallest x-coordinate (y taken as the
/// smaller of the two roots) -- the same ascending scan the frozen
/// constructor uses, without the orbit folding.
fn factor_base(p: u128, b: usize) -> Vec<Pt> {
    let mut fb = Vec::with_capacity(b);
    let mut x = 0u128;
    while fb.len() < b {
        let rhs = add(mul(mul(x, x, p), x, p), BC, p);
        if let Some(y) = sqrt_mod(rhs, p) {
            let y = y.min(p - y);
            let pt = Pt { x, y };
            if on_curve(pt, p) { fb.push(pt); }
        }
        x += 1;
        assert!(x < p, "factor-base scan exhausted");
    }
    fb
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    if args.len() < 6 {
        eprintln!("usage: m4-backend P Px Py Qx Qy B MAX_RELATIONS");
        std::process::exit(2);
    }
    let p: u128 = args[0].parse().expect("p");
    let P = Pt { x: args[1].parse().expect("Px"), y: args[2].parse().expect("Py") };
    let Q = Pt { x: args[3].parse().expect("Qx"), y: args[4].parse().expect("Qy") };
    let b: usize = args[5].parse().expect("B");
    let max_rel: usize = args[6].parse().expect("MAX_RELATIONS");
    let max_attempts: u64 = if args.len() > 7 {
        args[7].parse().expect("MAX_ATTEMPTS")
    } else {
        50_000_000
    };

    assert!(p < (1u128 << 63), "arithmetic domain: p < 2^63");
    assert!(on_curve(P, p) && on_curve(Q, p), "P,Q off curve");

    let t0 = Instant::now();
    let fb = factor_base(p, b);

    // ---- pair table: every P_i + P_j, i < j --------------------------------
    let mut table: HashMap<u64, Vec<(u32, u32)>> = HashMap::with_capacity(b * b / 2);
    let mut sx: Vec<u128> = Vec::with_capacity(b * b / 2);
    let mut sy: Vec<u128> = Vec::with_capacity(b * b / 2);
    let mut sidx: Vec<(u32, u32)> = Vec::with_capacity(b * b / 2);
    for i in 0..b {
        for j in (i + 1)..b {
            if let Some(s) = add_pt(Some(fb[i]), Some(fb[j]), p) {
                table.entry(key(s.x, s.y)).or_default().push((i as u32, j as u32));
                sx.push(s.x);
                sy.push(s.y);
                sidx.push((i as u32, j as u32));
            }
        }
    }
    let npairs = sx.len();
    let build = t0.elapsed().as_secs_f64();

    // ---- self-test: a known 4-sum must be recovered by the lookup ----------
    {
        let s01 = add_pt(Some(fb[0]), Some(fb[1]), p).expect("selftest s01");
        let s23 = add_pt(Some(fb[2]), Some(fb[3]), p).expect("selftest s23");
        let target = add_pt(Some(s01), Some(s23), p).expect("selftest target");
        let dx = sub(target.x, s01.x, p);
        let lam = mul(add(target.y, s01.y, p), inv(dx, p), p);
        let x3 = sub(mul(lam, lam, p), add(target.x, s01.x, p), p);
        let y3 = sub(mul(lam, sub(target.x, x3, p), p), target.y, p);
        let ok = x3 == s23.x && y3 == s23.y && table.contains_key(&key(x3, y3));
        eprintln!("selftest: 4-sum lookup {}", if ok { "PASS" } else { "FAIL" });
        assert!(ok, "selftest failed: R - (P0+P1) != P2+P3");
    }

    // ---- target walk: R_t = Q + [t]P --------------------------------------
    let mut rel = 0usize;
    let mut attempts = 0u128;
    let mut candidates = 0u128;
    let mut verified = 0usize;
    let mut cur = Some(Q);
    let t1 = Instant::now();

    let mut d = vec![0u128; npairs];
    let mut pref = vec![0u128; npairs + 1];
    let mut dinv = vec![0u128; npairs];

    while rel < max_rel && attempts < max_attempts as u128 {
        let r = cur.expect("walk hit infinity");

        // denominators x_R - x_{ij}
        let mut acc = 1u128;
        pref[0] = 1;
        for i in 0..npairs {
            d[i] = sub(r.x, sx[i], p);
            acc = if d[i] == 0 { acc } else { mul(acc, d[i], p) };
            pref[i + 1] = acc;
        }
        // one inversion for the whole attempt
        let mut inv_all = inv(acc, p);
        for i in (0..npairs).rev() {
            if d[i] == 0 { dinv[i] = 0; continue; }
            dinv[i] = mul(inv_all, pref[i], p);
            inv_all = mul(inv_all, d[i], p);
        }

        for i in 0..npairs {
            candidates += 1;
            if d[i] == 0 { continue; }
            // R + (-S): slope is (r.y - (-sy))/(r.x - sx) = (r.y + sy)/(r.x - sx).
            let lam = mul(add(r.y, sy[i], p), dinv[i], p);
            let x3 = sub(mul(lam, lam, p), add(r.x, sx[i], p), p);
            let y3 = sub(mul(lam, sub(r.x, x3, p), p), r.y, p);
            if let Some(hits) = table.get(&key(x3, y3)) {
                for &(k, l) in hits {
                    let lhs = add_pt(
                        add_pt(Some(fb[sidx[i].0 as usize]), Some(fb[sidx[i].1 as usize]), p),
                        add_pt(Some(fb[k as usize]), Some(fb[l as usize]), p),
                        p,
                    );
                    if lhs == Some(r) {
                        rel += 1;
                        verified += 1;
                        if rel >= max_rel { break; }
                    }
                }
            }
            if rel >= max_rel { break; }
        }
        attempts += 1;
        if attempts % 20000 == 0 {
            eprintln!(
                "progress: attempts={} rel={} cand={} ({:.3}s)",
                attempts,
                rel,
                candidates,
                t1.elapsed().as_secs_f64()
            );
        }
        cur = add_pt(Some(r), Some(P), p);
        if cur.is_none() { cur = Some(Q); }
    }
    let walk = t1.elapsed().as_secs_f64();
    let total = t0.elapsed().as_secs_f64();

    println!("{}", serde_json::json!({
        "p": p.to_string(),
        "B": b,
        "factor_base_points": fb.len(),
        "pair_table_entries": npairs,
        "relations": rel,
        "verified": verified,
        "attempts": attempts as u64,
        "candidates": candidates as u64,
        "att_per_rel": attempts as f64 / rel as f64,
        "cand_per_rel": candidates as f64 / rel as f64,
        "cand_per_attempt": candidates as f64 / attempts as f64,
        "build_seconds": build,
        "walk_seconds": walk,
        "seconds": total,
        "s_per_rel": total / rel as f64,
    }));
}
