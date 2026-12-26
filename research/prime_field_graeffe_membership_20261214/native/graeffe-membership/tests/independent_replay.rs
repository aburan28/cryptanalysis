//! Independent replay of the published panel rows (`../../data/rows.jsonl`, hydrated from the
//! artifacts store through the tracked `.artifacts.json` pointers).
//!
//! This file shares no code with the crate's polynomial arithmetic. It re-implements the Graeffe
//! membership test from its definition — `G(C)(x^2) = (-1)^m C(x) C(-x)`, the Dickson shift
//! `x -> x + 2` by the binomial theorem, accept iff `G^t(C) = (x - c_top)^m` — and checks row by
//! row that it reproduces the verdicts the crate recorded for arms A (`graeffe`), A'
//! (`graeffe_sym`), B (`qring`; outside `sat_repeated`, where B is registered to differ) and C
//! (`rootfind`), that a root list, when the row has one, gives the same verdict through
//! `M_t(r) = c_top`, and that the recorded multiplication counts equal the closed forms.
//!
//! Without the data file the test skips and prints the hydrate command; `GRAEFE_REQUIRE_DATA=1`
//! makes the absence a failure. Every count it prints is an unverified assertion
//! `[pcc:unverified]`.

#![forbid(unsafe_code)]

use std::path::PathBuf;

const ARMS: [&str; 4] = ["graeffe", "graeffe_sym", "qring", "rootfind"];
const GRAEFFE: usize = 0;
const GRAEFFE_SYM: usize = 1;
const QRING: usize = 2;
const ROOTFIND: usize = 3;

struct Row {
    p: u64,
    m: usize,
    t: u32,
    c_top: u64,
    dickson: bool,
    class: String,
    poly: Vec<u64>,
    roots: Option<Vec<u64>>,
    perturbation: Option<(usize, u64)>,
    accept: [bool; 4],
    mul: [u64; 4],
}

// ---- minimal scanning of the crate's one-line JSON rows (no dependency) -------------------

fn after_key<'a>(line: &'a str, key: &str) -> &'a str {
    let needle = format!("\"{key}\":");
    match line.find(&needle) {
        Some(i) => &line[i + needle.len()..],
        None => panic!("row has no key {key}"),
    }
}

fn number_after(line: &str, key: &str) -> u64 {
    let s = after_key(line, key).trim_start();
    let end = s.find(|c: char| !c.is_ascii_digit()).unwrap_or(s.len());
    s[..end]
        .parse()
        .unwrap_or_else(|e| panic!("key {key}: {e}"))
}

fn array_after(line: &str, key: &str) -> Option<Vec<u64>> {
    let s = after_key(line, key).trim_start();
    if s.starts_with("null") {
        return None;
    }
    assert!(s.starts_with('['), "key {key} is neither null nor an array");
    let end = s.find(']').expect("unterminated array");
    Some(
        s[1..end]
            .split(',')
            .filter(|v| !v.is_empty())
            .map(|v| v.trim().parse().expect("integer entry"))
            .collect(),
    )
}

/// The integer that follows `"accept":<bool>,` inside an arm's object.
fn arm_mul(line: &str, arm: &str) -> u64 {
    let s = after_key(line, arm);
    let i = s
        .find("\"mul\":")
        .unwrap_or_else(|| panic!("arm {arm} has no mul field"));
    number_after(&s[i..], "mul")
}

fn parse_row(line: &str) -> Row {
    let accept = ARMS.map(|arm| {
        after_key(line, arm)
            .trim_start()
            .strip_prefix('{')
            .and_then(|s| s.strip_prefix("\"accept\":"))
            .map(|s| s.starts_with("true"))
            .unwrap_or_else(|| panic!("arm {arm} has no accept field"))
    });
    let cls = after_key(line, "class");
    let cls = &cls[1..cls[1..].find('"').map(|i| i + 1).expect("class")];
    Row {
        p: number_after(line, "p"),
        m: number_after(line, "m") as usize,
        t: number_after(line, "t") as u32,
        c_top: number_after(line, "c_top"),
        dickson: after_key(line, "kind").starts_with("\"dickson\""),
        class: cls.to_string(),
        poly: array_after(line, "poly").expect("poly"),
        roots: array_after(line, "roots"),
        perturbation: array_after(line, "perturbation").map(|v| (v[0] as usize, v[1])),
        accept,
        mul: ARMS.map(|arm| arm_mul(line, arm)),
    }
}

// ---- own arithmetic over F_p -----------------------------------------------------------

fn add(a: u64, b: u64, p: u64) -> u64 {
    let s = a + b;
    if s >= p {
        s - p
    } else {
        s
    }
}

fn sub(a: u64, b: u64, p: u64) -> u64 {
    add(a, p - b % p, p)
}

fn mul(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 * b as u128) % p as u128) as u64
}

fn pow(mut a: u64, mut e: u32, p: u64) -> u64 {
    let mut acc = 1;
    while e > 0 {
        if e % 2 == 1 {
            acc = mul(acc, a, p);
        }
        a = mul(a, a, p);
        e /= 2;
    }
    acc
}

/// Binomial coefficients mod p, rows 0..=n.
fn pascal(n: usize, p: u64) -> Vec<Vec<u64>> {
    let mut c = vec![vec![0u64; n + 1]; n + 1];
    for i in 0..=n {
        c[i][0] = 1;
        for j in 1..=i {
            c[i][j] = add(c[i - 1][j - 1], c[i - 1][j], p);
        }
    }
    c
}

/// One Graeffe step from the definition: the even part of `(-1)^m C(x) C(-x)`.
fn graeffe(c: &[u64], p: u64) -> Vec<u64> {
    let m = c.len() - 1;
    let cn: Vec<u64> = c
        .iter()
        .enumerate()
        .map(|(k, &v)| if k % 2 == 1 { sub(0, v, p) } else { v })
        .collect();
    let mut d = vec![0u64; 2 * m + 1];
    for (i, &ci) in c.iter().enumerate() {
        for (k, &ck) in cn.iter().enumerate() {
            d[i + k] = add(d[i + k], mul(ci, ck, p), p);
        }
    }
    for (k, &v) in d.iter().enumerate() {
        assert!(
            k % 2 == 0 || v == 0,
            "odd coefficient {k} of C(x)C(-x) is nonzero"
        );
    }
    (0..=m)
        .map(|j| {
            let v = d[2 * j];
            if m % 2 == 1 {
                sub(0, v, p)
            } else {
                v
            }
        })
        .collect()
}

/// `g(x + a)` by the binomial theorem.
fn shift(g: &[u64], a: u64, p: u64) -> Vec<u64> {
    let n = g.len() - 1;
    let c = pascal(n, p);
    let mut out = vec![0u64; n + 1];
    for (i, &gi) in g.iter().enumerate() {
        for j in 0..=i {
            let factor = mul(c[i][j], pow(a, (i - j) as u32, p), p);
            out[j] = add(out[j], mul(gi, factor, p), p);
        }
    }
    out
}

/// `(x - c)^m` by the binomial theorem, coefficients from the constant term up.
fn x_minus_c_pow(c: u64, m: usize, p: u64) -> Vec<u64> {
    let bin = pascal(m, p);
    (0..=m)
        .map(|j| mul(bin[m][j], pow(sub(0, c, p), (m - j) as u32, p), p))
        .collect()
}

/// `M_t(r)` for the Kummer tower (`dickson == false`) or the Dickson tower.
fn tower(r: u64, dickson: bool, t: u32, p: u64) -> u64 {
    let mut v = r % p;
    for _ in 0..t {
        v = mul(v, v, p);
        if dickson {
            v = sub(v, 2, p);
        }
    }
    v
}

fn from_roots(roots: &[u64], p: u64) -> Vec<u64> {
    let mut c = vec![1u64];
    for &r in roots {
        let mut next = vec![0u64; c.len() + 1];
        for (i, &v) in c.iter().enumerate() {
            next[i + 1] = add(next[i + 1], v, p);
            next[i] = sub(next[i], mul(v, r, p), p);
        }
        c = next;
    }
    c
}

fn independent_verdict(row: &Row) -> bool {
    let p = row.p;
    let mut cur = row.poly.clone();
    for _ in 0..row.t {
        cur = graeffe(&cur, p);
        if row.dickson {
            cur = shift(&cur, 2, p);
        }
    }
    cur == x_minus_c_pow(row.c_top, row.m, p)
}

// ---- the replay -----------------------------------------------------------------------

#[test]
fn independent_graeffe_replays_every_published_row() {
    let path = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../data/rows.jsonl");
    let text = match std::fs::read_to_string(&path) {
        Ok(t) => t,
        Err(_) => {
            let required =
                std::env::var_os("GRAEFE_REQUIRE_DATA").is_some_and(|v| !v.is_empty() && v != "0");
            if required {
                panic!("{} is absent", path.display());
            }
            eprintln!(
                "skip: {} is absent; hydrate with ARTIFACTS_REMOTE=file://<store clone>/store \
                 python3 tools/artifacts/artifacts.py pull research/prime_field_graeffe_membership_20261214",
                path.display()
            );
            return;
        }
    };
    let rows: Vec<Row> = text
        .lines()
        .filter(|l| !l.trim().is_empty())
        .map(parse_row)
        .collect();
    assert_eq!(
        rows.len(),
        7056,
        "published panel row count [pcc:unverified]"
    );

    let mut by_roots_checked = 0usize;
    for (i, row) in rows.iter().enumerate() {
        assert_eq!(row.poly.len(), row.m + 1, "row {i}: degree");
        assert_eq!(row.poly[row.m], 1, "row {i}: monic");
        let v = independent_verdict(row);
        assert_eq!(
            v, row.accept[GRAEFFE],
            "row {i}: independent Graeffe vs arm A"
        );
        assert_eq!(
            v, row.accept[GRAEFFE_SYM],
            "row {i}: independent Graeffe vs arm A'"
        );
        assert_eq!(
            v, row.accept[ROOTFIND],
            "row {i}: independent Graeffe vs arm C (rootfind)"
        );
        if row.class == "sat_repeated" {
            assert!(
                v && !row.accept[QRING],
                "row {i}: sat_repeated registered pattern"
            );
        } else {
            assert_eq!(
                v, row.accept[QRING],
                "row {i}: independent Graeffe vs arm B (qring)"
            );
        }

        // Closed forms under dense counting (PROTOCOL.md amendment A1).
        let (m, t) = (row.m as u64, row.t as u64);
        let target = m * (m + 1) / 2;
        let shift_work = if row.dickson { m * (m + 1) / 2 } else { 0 };
        assert_eq!(
            row.mul[GRAEFFE],
            t * (m + 1) * (m + 1) + t * shift_work + target,
            "row {i}: arm A closed form"
        );
        assert_eq!(
            row.mul[GRAEFFE_SYM],
            t * ((m + 1) + m * m / 4) + t * shift_work + target,
            "row {i}: arm A' closed form"
        );
        assert_eq!(
            row.mul[QRING],
            t * (3 * m * m - m) / 2,
            "row {i}: arm B closed form"
        );

        if let Some(roots) = &row.roots {
            let mut rebuilt = from_roots(roots, row.p);
            if let Some((idx, delta)) = row.perturbation {
                rebuilt[idx] = add(rebuilt[idx], delta, row.p);
            }
            assert_eq!(
                rebuilt, row.poly,
                "row {i}: roots do not rebuild the polynomial"
            );
            if row.perturbation.is_none() {
                let by_roots = !roots.is_empty()
                    && roots
                        .iter()
                        .all(|&r| tower(r, row.dickson, row.t, row.p) == row.c_top);
                assert_eq!(
                    v, by_roots,
                    "row {i}: independent Graeffe vs root membership"
                );
                by_roots_checked += 1;
            }
        }
    }
    eprintln!(
        "independent replay: {} rows, {} with a root list checked through M_t = c_top [pcc:unverified]",
        rows.len(),
        by_roots_checked
    );
}
