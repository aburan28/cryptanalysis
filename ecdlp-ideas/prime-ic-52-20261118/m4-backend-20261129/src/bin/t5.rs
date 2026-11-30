//! t=5 index-calculus relation finder (prime-field ECDLP), 2+3 split.
//!
//! Relation: R = P_a + P_b + (P_c + P_d + P_e), i.e. a pair sum plus a triple
//! sum.  Build the table of unordered triple sums T ({P_i+P_j+P_k}), then for
//! each walked point R enumerate unordered pairs S and look up R - S in the
//! triple table.  Per attempt cost C(b,2), table size C(b,3) -- the split that
//! the time/memory balance for t=5 predicts.
//!
//! Predicted law (see m4-backend): cand/rel = 6 p / b^3, so
//!     cost for b relations = 6p/b^2, LA = b^2  =>  b = p^{1/4}, time = p^{1/2},
//!     memory = b^3 = p^{3/4}.
//!
//! Usage: t5 P Px Py Qx Qy B MAX_RELATIONS [MAX_ATTEMPTS]

use std::collections::HashMap;
use std::time::Instant;

const A: u128 = 0;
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

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    if args.len() < 7 {
        eprintln!("usage: t5 P Px Py Qx Qy B MAX_RELATIONS [MAX_ATTEMPTS] [PROBE_ARITY]");
        eprintln!("  triple table fixed (a=3); PROBE_ARITY 1 -> t=4, 2 -> t=5 (default 2)");
        std::process::exit(2);
    }
    let p: u128 = args[0].parse().expect("p");
    let pp = Pt { x: args[1].parse().expect("Px"), y: args[2].parse().expect("Py") };
    let qq = Pt { x: args[3].parse().expect("Qx"), y: args[4].parse().expect("Qy") };
    let b: usize = args[5].parse().expect("B");
    let max_rel: usize = args[6].parse().expect("MAX_RELATIONS");
    let max_attempts: u128 = if args.len() > 7 {
        args[7].parse().expect("MAX_ATTEMPTS")
    } else {
        200_000_000_000
    };
    let probe: usize = if args.len() > 8 {
        args[8].parse().expect("PROBE_ARITY")
    } else {
        2
    };
    assert!(probe == 1 || probe == 2, "PROBE_ARITY must be 1 or 2");
    let single = probe == 1;

    assert!(p < (1u128 << 63), "arithmetic domain");
    assert!(on_curve(pp, p) && on_curve(qq, p), "P,Q off curve");

    let t0 = Instant::now();
    let fb = factor_base(p, b);

    // ---- triple table: unordered P_i + P_j + P_k --------------------------
    let mut table: HashMap<u64, Vec<(u32, u32, u32)>> = HashMap::new();
    let mut tx: Vec<u128> = Vec::new();
    let mut ty: Vec<u128> = Vec::new();
    let mut tidx: Vec<(u32, u32, u32)> = Vec::new();
    for i in 0..b {
        for j in (i + 1)..b {
            let ij = match add_pt(Some(fb[i]), Some(fb[j]), p) { Some(v) => v, None => continue };
            for l in (j + 1)..b {
                if let Some(s) = add_pt(Some(ij), Some(fb[l]), p) {
                    table.entry(key(s.x, s.y)).or_default().push((i as u32, j as u32, l as u32));
                    tx.push(s.x);
                    ty.push(s.y);
                    tidx.push((i as u32, j as u32, l as u32));
                }
            }
        }
    }
    let ntri = tx.len();
    let build = t0.elapsed().as_secs_f64();

    // ---- probe list: single points (t=4) or pairs (t=5) -------------------
    let mut px: Vec<u128> = Vec::with_capacity(if single { b } else { b * b / 2 });
    let mut py: Vec<u128> = Vec::with_capacity(if single { b } else { b * b / 2 });
    let mut pidx: Vec<(u32, u32)> = Vec::with_capacity(if single { b } else { b * b / 2 });
    if single {
        for i in 0..b {
            px.push(fb[i].x);
            py.push(fb[i].y);
            pidx.push((i as u32, i as u32));
        }
    } else {
        for i in 0..b {
            for j in (i + 1)..b {
                if let Some(s) = add_pt(Some(fb[i]), Some(fb[j]), p) {
                    px.push(s.x);
                    py.push(s.y);
                    pidx.push((i as u32, j as u32));
                }
            }
        }
    }
    let npair = px.len();

    // ---- self-test: R = T + S must be recovered as R - S = T ---------------
    {
        let (t3, s2) = if single {
            (
                add_pt(add_pt(Some(fb[1]), Some(fb[2]), p), Some(fb[3]), p).expect("t3"),
                fb[0],
            )
        } else {
            (
                add_pt(add_pt(Some(fb[0]), Some(fb[1]), p), Some(fb[2]), p).expect("t3"),
                add_pt(Some(fb[3]), Some(fb[4]), p).expect("s2"),
            )
        };
        let target = add_pt(Some(t3), Some(s2), p).expect("target");
        let lam = mul(add(target.y, s2.y, p), inv(sub(target.x, s2.x, p), p), p);
        let x3 = sub(mul(lam, lam, p), add(target.x, s2.x, p), p);
        let y3 = sub(mul(lam, sub(target.x, x3, p), p), target.y, p);
        let ok = x3 == t3.x && y3 == t3.y && table.contains_key(&key(x3, y3));
        eprintln!("selftest: t={} lookup {}", 3 + probe, if ok { "PASS" } else { "FAIL" });
        assert!(ok, "selftest failed");
    }

    let mut rel = 0usize;
    let mut attempts: u128 = 0;
    let mut candidates: u128 = 0;
    let mut verified = 0usize;
    let mut rows: Vec<(u128, Vec<u32>)> = Vec::new();
    let mut cur = Some(qq);
    let mut d = vec![0u128; npair];
    let mut pref = vec![0u128; npair + 1];
    let mut dinv = vec![0u128; npair];
    let t1 = Instant::now();

    while rel < max_rel && attempts < max_attempts {
        let r = cur.expect("walk hit infinity");

        let mut acc = 1u128;
        pref[0] = 1;
        for i in 0..npair {
            d[i] = sub(r.x, px[i], p);
            if d[i] != 0 { acc = mul(acc, d[i], p); }
            pref[i + 1] = acc;
        }
        let mut inv_all = inv(acc, p);
        for i in (0..npair).rev() {
            if d[i] == 0 { dinv[i] = 0; continue; }
            dinv[i] = mul(inv_all, pref[i], p);
            inv_all = mul(inv_all, d[i], p);
        }

        for i in 0..npair {
            candidates += 1;
            if d[i] == 0 { continue; }
            let lam = mul(add(r.y, py[i], p), dinv[i], p);
            let x3 = sub(mul(lam, lam, p), add(r.x, px[i], p), p);
            let y3 = sub(mul(lam, sub(r.x, x3, p), p), r.y, p);
            if let Some(hits) = table.get(&key(x3, y3)) {
                for &(ci, cj, cl) in hits {
                    let pair = if single {
                        Some(fb[pidx[i].0 as usize])
                    } else {
                        add_pt(Some(fb[pidx[i].0 as usize]), Some(fb[pidx[i].1 as usize]), p)
                    };
                    let tri = add_pt(
                        add_pt(Some(fb[ci as usize]), Some(fb[cj as usize]), p),
                        Some(fb[cl as usize]),
                        p,
                    );
                    if add_pt(pair, tri, p) == Some(r) {
                        let mut idx = vec![ci, cj, cl];
                        if single { idx.push(pidx[i].0) } else { idx.push(pidx[i].0); idx.push(pidx[i].1) }
                        rows.push((attempts, idx));
                        rel += 1;
                        verified += 1;
                        if rel >= max_rel { break; }
                    }
                }
            }
            if rel >= max_rel { break; }
        }
        attempts += 1;
        if attempts % 2000 == 0 {
            eprintln!("progress: att={} rel={} cand={} ({:.2}s)",
                      attempts, rel, candidates, t1.elapsed().as_secs_f64());
        }
        cur = add_pt(Some(r), Some(pp), p);
        if cur.is_none() { cur = Some(qq); }
    }
    let walk = t1.elapsed().as_secs_f64();
    let total = t0.elapsed().as_secs_f64();
    let rf = rel.max(1) as f64;

    println!("{}", serde_json::json!({
        "t": 3 + probe,
        "probe_arity": probe,
        "p": p.to_string(),
        "B": b,
        "triple_entries": ntri,
        "pair_entries": npair,
        "relations": rel,
        "rows": rows.iter().map(|(s,i)| serde_json::json!([s, i])).collect::<Vec<_>>(),
        "verified": verified,
        "attempts": attempts as u64,
        "candidates": candidates as u64,
        "att_per_rel": attempts as f64 / rf,
        "cand_per_rel": candidates as f64 / rf,
        "cand_per_attempt": candidates as f64 / attempts.max(1) as f64,
        "C6": candidates as f64 / rf * (b as f64).powi(3) / p as f64,
        "build_seconds": build,
        "walk_seconds": walk,
        "seconds": total,
        "s_per_rel": s_per_rel(total, rel),
    }));
}

fn s_per_rel(total: f64, rel: usize) -> f64 {
    if rel == 0 { f64::INFINITY } else { total / rel as f64 }
}
