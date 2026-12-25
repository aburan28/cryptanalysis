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
    verify_quotients(&p, &h, &mut out);
    out
}
// For y² = c0 + c1*x + c2*x² + c3*x³ use (X,Y)=(c3*x,c3*y).
struct Cubic<'a> {
    p: &'a N,
    a: N,
    b: N,
    c: N,
}
type Point = Option<(N, N)>;
impl<'a> Cubic<'a> {
    fn new(p: &'a N, coeff: [N; 4]) -> Self {
        let [d, e, f, g] = coeff.map(|x| x % p);
        assert_ne!(g, zero());
        let a = f;
        let b = e * &g % p;
        let c = d * &g * &g % p;
        let disc = (&a * &a * &b * &b
            + 18u8 * &a * &b * &c
            + (p - 4u8) * (&b * &b * &b + &a * &a * &a * &c)
            + (p - (N::from(27u8) % p)) * &c * &c)
            % p;
        assert_ne!(disc, zero(), "singular cubic");
        Self { p, a, b, c }
    }
    fn rhs(&self, x: &N) -> N {
        (((x + &self.a) * x + &self.b) * x + &self.c) % self.p
    }
    fn add(&self, left: &Point, right: &Point) -> Point {
        let p = self.p;
        let (Some((x, y)), Some((u, v))) = (left, right) else {
            return left.clone().or_else(|| right.clone());
        };
        if x == u && (y + v) % p == zero() {
            return None;
        }
        let (top, bottom) = if x == u {
            (3u8 * x * x + 2u8 * &self.a * x + &self.b, 2u8 * y)
        } else {
            (v + p - y, u + p - x)
        };
        let s = top * bottom.modinv(p).unwrap() % p;
        let h = (&s * &s + 3u8 * p - &self.a - x - u) % p;
        let k = (s * (x + p - &h) + p - y) % p;
        assert_eq!(&k * &k % p, self.rhs(&h));
        Some((h, k))
    }
    fn multiple(&self, point: &Point, n: &N) -> Point {
        let mut r = None;
        for i in (0..n.bits()).rev() {
            r = self.add(&r, &r);
            if n.bit(i) {
                r = self.add(&r, point);
            }
        }
        r
    }
    fn order_check(&self, n: &N, out: &mut String) -> bool {
        let p = self.p;
        assert_eq!(p % 4u8, N::from(3u8));
        let (x, y) = (0u32..1024)
            .find_map(|i| {
                let x = N::from(i);
                let r = self.rhs(&x);
                let y = r.modpow(&((p + one()) >> 2), p);
                (&y * &y % p == r).then_some((x, y))
            })
            .unwrap();
        writeln!(
            out,
            "cubic a={} b={} c={} point=({x},{y})",
            self.a, self.b, self.c
        )
        .unwrap();
        let pt = Some((x, y));
        let m = 2u8 * (p + one()) - n;
        let killed = self.multiple(&pt, n).is_none();
        let other = self.multiple(&pt, &m).is_none();
        let successor = self.multiple(&pt, &(n + one())) == pt;
        writeln!(
            out,
            "n_zero={killed} opposite_zero={other} successor_equals_point={successor}"
        )
        .unwrap();
        killed && !other && successor
    }
}
fn quotient<'a>(p: &'a N, h: &Form, swap: Option<&N>) -> Cubic<'a> {
    let (a, b, c, d, e) = (
        get(h, 3, 0),
        get(h, 0, 3),
        get(h, 2, 2),
        get(h, 1, 1),
        get(h, 0, 0),
    );
    assert_eq!(h.len(), 5);
    assert_ne!(c, zero());
    assert_ne!(e, zero());
    if let Some(k) = swap {
        assert_eq!(&a * k.pow(3) % p, b);
        let v = 3u8 * &a * k;
        Cubic::new(
            p,
            [
                &d * &d + (p - 4u8) * &c * &e,
                (p - 2u8) * &v * &d,
                &v * &v,
                (p - 4u8) * &c * &a,
            ],
        )
    } else {
        let v = 2u8 * &a * &b;
        Cubic::new(
            p,
            [
                &v * &v,
                (p - 2u8) * &v * &d,
                &d * &d + (p - 4u8) * &e * &c,
                2u8 * &e,
            ],
        )
    }
}
fn verify_quotients(p: &N, h: &Form, out: &mut String) {
    assert_smooth(p, h);
    let n = num("0xFFFFFFFF00000000FFFFFFFFFFFFFFFFBCE6FAADA7179E84F3B9CAC2FC632551");
    assert!(2u8 * &n > p + one() + (one() << 129usize));
    let maps = candidates(h, p);
    assert_eq!(maps.len(), 6);
    for (s, a) in &maps {
        assert_eq!(transform(h, *s, a, p), *h);
    }
    let swaps: Vec<_> = maps.iter().filter(|(s, _)| *s).map(|(_, a)| a).collect();
    assert_ne!(swaps[0], swaps[1]);
    let mut pass = true;
    for kind in [None, Some(swaps[0]), Some(swaps[1]), Some(swaps[2])] {
        writeln!(out, "reflection={kind:?}").unwrap();
        pass &= quotient(p, h, kind).order_check(&n, out);
    }
    assert!(pass, "order check failed");
    let t = p + one() - &n;
    let mut l = vec![num_bigint::BigInt::from(1)];
    for _ in 0..3 {
        let mut next = vec![num_bigint::BigInt::default(); l.len() + 2];
        for (i, v) in l.iter().enumerate() {
            next[i] += v;
            next[i + 1] -= v * num_bigint::BigInt::from(t.clone());
            next[i + 2] += v * num_bigint::BigInt::from(p.clone());
        }
        l = next;
    }
    let t = num_bigint::BigInt::from(t);
    let p = num_bigint::BigInt::from(p.clone());
    let b = (&t * &t + &p) * 3u8;
    let predicted = vec![
        1.into(),
        -&t * 3u8,
        b.clone(),
        -&t * (&t * &t + &p * 6u8),
        &p * b,
        -&t * &p * &p * 3u8,
        p.pow(3),
    ];
    assert_eq!(l, predicted);
    writeln!(out, "L low to high = {l:?}").unwrap();
}
// A singularity on uv != 0 gives a multiple root of the rotation discriminant.
fn assert_smooth(p: &N, h: &Form) {
    let (a, b, c, d, e) = (
        get(h, 3, 0),
        get(h, 0, 3),
        get(h, 2, 2),
        get(h, 1, 1),
        get(h, 0, 0),
    );
    assert!([&a, &b, &c, &e].iter().all(|v| **v != zero()));
    let mut f = vec![
        &e * &e,
        2u8 * &e * &d,
        &d * &d + 2u8 * &c * &e,
        2u8 * &c * &d + (p - 4u8) * &a * &b,
        &c * &c,
    ];
    for x in &mut f {
        *x %= p;
    }
    let mut g: Vec<N> = (1..5).map(|i: usize| (&f[i] * i) % p).collect();
    while !g.is_empty() {
        let inv = g.last().unwrap().modinv(p).unwrap();
        while f.len() >= g.len() {
            let j = f.len() - g.len();
            let v = p - (f.last().unwrap() * &inv % p);
            for (i, x) in g.iter().enumerate() {
                f[i + j] = (&f[i + j] + x * &v) % p;
            }
            while f.last() == Some(&zero()) {
                f.pop();
            }
        }
        std::mem::swap(&mut f, &mut g);
    }
    assert_eq!(f.len(), 1, "repeated discriminant root");
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    #[should_panic(expected = "singular cubic")]
    fn singular() {
        Cubic::new(&7u8.into(), [zero(), zero(), zero(), one()]);
    }
    #[test]
    fn counted_five() {
        let p = 5u8.into();
        let c = Cubic::new(&p, [zero(), one(), zero(), one()]);
        let pt = Some((2u8.into(), zero()));
        assert_eq!(c.rhs(&2u8.into()), zero());
        assert!(c.multiple(&pt, &4u8.into()).is_none());
        assert_eq!(c.multiple(&pt, &5u8.into()), pt);
    }
    #[test]
    fn small_projection() {
        let p = N::from(13u8);
        let h = Form::from([
            ((2, 2), one()),
            ((3, 0), one()),
            ((0, 3), one()),
            ((1, 1), one()),
            ((0, 0), one()),
        ]);
        assert_smooth(&p, &h);
        let rot = quotient(&p, &h, None);
        let refl = quotient(&p, &h, Some(&one()));
        let count = |c: &Cubic<'_>| {
            (0..13u8)
                .map(|x| {
                    let r = c.rhs(&x.into());
                    (0..13u8).filter(|&y| N::from(y * y % 13) == r).count()
                })
                .sum::<usize>()
                + 1
        };
        let mut total = 2usize;
        for u in 0..13i64 {
            for v in 0..13i64 {
                let r = u * v;
                if (r * r + u.pow(3) + v.pow(3) + r + 1) % 13 != 0 {
                    continue;
                }
                total += 1;
                let s = u + v;
                let b = 1 - 3 * s;
                assert_eq!(((2 * r + b).pow(2) - b * b + 4 * (s.pow(3) + 1)) % 13, 0);
                let y = u.pow(3) - v.pow(3);
                assert_eq!((y * y - (r * r + r + 1).pow(2) + 4 * r.pow(3)) % 13, 0);
            }
        }
        assert_eq!(total + 28, count(&rot) + 2 * count(&refl));
    }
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
