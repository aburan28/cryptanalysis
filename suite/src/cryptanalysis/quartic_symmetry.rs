//! Rational contact stabilizers of the fixed P-256 plane quartic.
use num_bigint::BigUint as N;
use serde_json::Value;
use sha2::{Digest, Sha256};
use std::collections::BTreeMap;
use std::fmt::Write;
type Form = BTreeMap<(usize, usize), N>;
fn num(s: &str) -> N {
    N::parse_bytes(s.strip_prefix("0x").unwrap().as_bytes(), 16).unwrap()
}
fn one() -> N {
    1u8.into()
}
fn zero() -> N {
    N::default()
}
fn get(f: &Form, i: usize, j: usize) -> N {
    f.get(&(i, j)).cloned().unwrap_or_default()
}

// X=1. Substitute affine linear forms into Y,Z.
fn sub(f: &Form, y: [N; 3], z: [N; 3], p: &N) -> Form {
    let mut out = Form::new();
    for (&(i, j), c) in f {
        let mut g = Form::from([((0, 0), c.clone())]);
        for k in 0..i + j {
            let mut next = Form::new();
            for ((a, b), v) in g {
                for (t, w) in (if k < i { &y } else { &z }).iter().enumerate() {
                    *next
                        .entry((a + usize::from(t == 1), b + usize::from(t == 2)))
                        .or_default() += &v * w;
                }
            }
            g = next;
        }
        for (m, v) in g {
            *out.entry(m).or_default() += v;
        }
    }
    out.retain(|_, v| {
        *v %= p;
        *v != zero()
    });
    out
}
fn normalize(f: &Form, q: [N; 2], p: &N) -> Form {
    assert_ne!(q[0], q[1]);
    let g = sub(
        f,
        [zero(), q[0].clone(), q[1].clone()],
        [zero(), one(), one()],
        p,
    );
    for i in [0, 1, 3, 4] {
        assert_eq!(get(&g, i, 4 - i), zero(), "wrong contact");
    }
    let inv = (get(&g, 2, 2) * 2u8).modinv(p).unwrap();
    let s = (p - get(&g, 1, 2)) * &inv % p;
    let t = (p - get(&g, 2, 1)) * &inv % p;
    let h = sub(&g, [s, one(), zero()], [t, zero(), one()], p);
    assert_eq!(get(&h, 1, 2), zero());
    assert_eq!(get(&h, 2, 1), zero());
    h
}
fn candidates(f: &Form, p: &N) -> Vec<(bool, N)> {
    let a = get(f, 3, 0);
    let b = get(f, 0, 3);
    assert!(a != zero() && b != zero() && get(f, 2, 2) != zero());
    let m = (p - one()) / 3u8;
    assert_eq!(&m * 3u8 + one(), *p);
    let e = N::from(3u8).modinv(&m).unwrap();
    let w = (2u32..=256)
        .map(|x| N::from(x).modpow(&m, p))
        .find(|x| *x != one() && *x != zero())
        .unwrap();
    assert_eq!(w.modpow(&3u8.into(), p), one());
    let mut out = vec![];
    for (swap, r) in [(false, one()), (true, &b * a.modinv(p).unwrap() % p)] {
        let mut x = r.modpow(&e, p);
        if x.modpow(&3u8.into(), p) != r {
            continue;
        }
        for _ in 0..3 {
            out.push((swap, x.clone()));
            x = x * &w % p;
        }
    }
    out
}
fn transform(f: &Form, swap: bool, a: &N, p: &N) -> Form {
    let b = a.modinv(p).unwrap();
    if swap {
        sub(f, [zero(), zero(), a.clone()], [zero(), b, zero()], p)
    } else {
        sub(f, [zero(), a.clone(), zero()], [zero(), zero(), b], p)
    }
}
fn read(name: &str, sha: &str) -> Value {
    let raw = std::fs::read(format!(
        "{}/../experiments/nist-333-transfer-20261120/artifacts/{name}.json",
        env!("CARGO_MANIFEST_DIR")
    ))
    .unwrap();
    assert_eq!(format!("{:x}", Sha256::digest(&raw)), sha);
    serde_json::from_slice(&raw).unwrap()
}
/// Print normalized coefficients and obstructions.
///
/// # Panics
/// On changed inputs or invalid normalization.
pub fn report() -> String {
    let p = num("0xFFFFFFFF00000001000000000000000000000000FFFFFFFFFFFFFFFFFFFFFFFF");
    let q = read(
        "p256_jacobian_prerequisites",
        "7e76516f04338e526335aef8ea182e869f951a21a03b9e2c3edfc486a8783689",
    );
    assert_eq!(num(q["field_prime"].as_str().unwrap()), p);
    let pts = [0usize, 1].map(|i| {
        let v = &q["points"][i]["projective_xyz"];
        assert_eq!(num(v[0].as_str().unwrap()), zero());
        assert_eq!(num(v[2].as_str().unwrap()), one());
        num(v[1].as_str().unwrap())
    });
    let data = read(
        "p256_full_bitangents",
        "a4b4acc2f93d32d1fd81d4b1cb230e1a1e15edb7d42aeb7d287ef87b130c3ec6",
    );
    let mut f = Form::new();
    for row in data["frobenius_descent"]["hilbert_90_descent"]["base_field_quartic"]
        .as_array()
        .unwrap()
    {
        let [i, j, k]: [usize; 3] = serde_json::from_value(row["exponents_xyz"].clone()).unwrap();
        assert_eq!(i + j + k, 4);
        assert!(f
            .insert((j, k), num(row["coefficient"].as_str().unwrap()))
            .is_none());
    }
    let h = normalize(&f, pts, &p);
    let mut out = String::new();
    for ((i, j), v) in &h {
        writeln!(out, "u^{i} v^{j} = {v}").unwrap();
    }
    let mut accepted = 0;
    for (swap, a) in candidates(&h, &p) {
        let g = transform(&h, swap, &a, &p);
        write!(out, "swap={swap} a={a} ").unwrap();
        if g == h {
            accepted += 1;
            writeln!(out, "accepted").unwrap();
        } else {
            let &(i, j) = h
                .keys()
                .chain(g.keys())
                .find(|m| g.get(m) != h.get(m))
                .unwrap();
            writeln!(
                out,
                "rejected ({i},{j}) delta={}",
                (&p + get(&g, i, j) - get(&h, i, j)) % &p
            )
            .unwrap();
        }
    }
    writeln!(out, "stabilizer size = {accepted}").unwrap();
    out
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn symmetric_then_mutated() {
        let p = N::from(7u8);
        let mut f = Form::from([
            ((2, 2), one()),
            ((3, 0), one()),
            ((0, 3), one()),
            ((0, 0), one()),
        ]);
        let count = |h: &Form| {
            candidates(h, &p)
                .iter()
                .filter(|(s, a)| transform(h, *s, a, &p) == *h)
                .count()
        };
        assert_eq!(count(&f), 6);
        f.insert((1, 0), one());
        assert_eq!(count(&f), 1);
        f.insert((0, 3), 3u8.into());
        assert_eq!(candidates(&f, &p).len(), 3);
    }
}
