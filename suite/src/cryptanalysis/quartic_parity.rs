//! Independent parity check for two fixed plane quartic fixtures.
//! No theta labels are read. See FROBENIUS_PARITY_PROTOCOL.md.
use num_bigint::BigUint as N;
use serde_json::Value;
use std::array::from_fn;
type F = [N; 3];
type Line = [F; 3];
type Term = ([usize; 3], F);
struct Field {
    p: N,
    reduction: F,
}
fn number(s: &str) -> N {
    if let Some(hex) = s.strip_prefix("0x") {
        N::parse_bytes(hex.as_bytes(), 16).unwrap()
    } else {
        s.parse().unwrap()
    }
}
fn scalar(n: N) -> F {
    [n, N::default(), N::default()]
}
fn one() -> F {
    scalar(1u8.into())
}
fn zero() -> F {
    F::default()
}
fn element(v: &Value) -> F {
    assert_eq!(v.as_array().unwrap().len(), 3);
    from_fn(|i| number(v[i].as_str().unwrap()))
}
impl Field {
    fn add(&self, a: &F, b: &F) -> F {
        from_fn(|i| (&a[i] + &b[i]) % &self.p)
    }
    fn sub(&self, a: &F, b: &F) -> F {
        from_fn(|i| (&a[i] + &self.p - &b[i]) % &self.p)
    }
    fn mul(&self, a: &F, b: &F) -> F {
        let mut r: [N; 5] = Default::default();
        for (i, x) in a.iter().enumerate() {
            for (j, y) in b.iter().enumerate() {
                r[i + j] += x * y;
            }
        }
        for i in [4, 3] {
            let v = &r[i] % &self.p;
            for j in 0..3 {
                r[i - 3 + j] += &v * &self.reduction[j];
            }
        }
        from_fn(|i| &r[i] % &self.p)
    }
    fn frob(&self, a: &F) -> F {
        let mut r = one();
        for i in (0..self.p.bits()).rev() {
            r = self.mul(&r, &r);
            if self.p.bit(i) {
                r = self.mul(&r, a);
            }
        }
        r
    }
    fn proportional(&self, a: &[F], b: &[F]) -> bool {
        let Some(i) = a.iter().position(|x| *x != zero()) else {
            return false;
        };
        b[i] != zero()
            && a.iter()
                .zip(b)
                .all(|(x, y)| self.mul(x, &b[i]) == self.mul(y, &a[i]))
    }
    fn rank(&self, mut rows: Vec<Vec<F>>) -> usize {
        let mut d = 0;
        for j in 0..rows[0].len() {
            let Some(i) = (d..rows.len()).find(|&i| rows[i][j] != zero()) else {
                continue;
            };
            rows.swap(d, i);
            let pivot = &rows[d].clone();
            for row in &mut rows[d + 1..] {
                let factor = row[j].clone();
                if factor == zero() {
                    continue;
                }
                for k in j..row.len() {
                    row[k] = self.sub(&self.mul(&row[k], &pivot[j]), &self.mul(&factor, &pivot[k]));
                }
            }
            d += 1;
        }
        d
    }
    // Restrict a monomial to the line in homogeneous binary coordinates.
    fn restrict(&self, l: &Line, m: [usize; 3]) -> Vec<F> {
        let i = l.iter().position(|x| *x != zero()).unwrap();
        let (j, k) = ((i + 1) % 3, (i + 2) % 3);
        let mut a = vec![zero(); m[k] + 1];
        a[m[k]] = one();
        for _ in 0..m[j] + m[k] {
            a[m[k]] = self.mul(&a[m[k]], &l[i]);
        }
        for _ in 0..m[i] {
            let mut b = vec![zero(); a.len() + 1];
            for (r, v) in a.iter().enumerate() {
                b[r] = self.sub(&b[r], &self.mul(v, &l[j]));
                b[r + 1] = self.sub(&b[r + 1], &self.mul(v, &l[k]));
            }
            a = b;
        }
        a.resize(m.iter().sum::<usize>() + 1, zero());
        a
    }
    fn contact(&self, l: &Line, q: &[Term]) -> Vec<Vec<F>> {
        let mut a = vec![zero(); 5];
        for (m, c) in q {
            for (v, u) in a.iter_mut().zip(self.restrict(l, *m)) {
                *v = self.add(v, &self.mul(c, &u));
            }
        }
        let h = a.iter().position(|x| *x != zero()).unwrap();
        assert_eq!(h % 2, 0);
        let mut b = [zero(), zero(), zero()];
        let x = &a[h];
        let twice = self.add(x, x);
        b[h / 2] = self.mul(&twice, &self.add(&twice, &twice));
        if h < 4 {
            b[h / 2 + 1] = self.mul(&self.add(&twice, &twice), &a[h + 1]);
        }
        if h == 0 {
            b[2] = self.sub(
                &self.mul(&self.add(&twice, &twice), &a[2]),
                &self.mul(&a[1], &a[1]),
            );
        }
        let mut sq = vec![zero(); 5];
        for (i, u) in b.iter().enumerate() {
            for (j, v) in b.iter().enumerate() {
                sq[i + j] = self.add(&sq[i + j], &self.mul(u, v));
            }
        }
        assert!(self.proportional(&a, &sq), "not a bitangent");
        let t = h / 2;
        let columns: Vec<_> = monomials(2)
            .into_iter()
            .map(|m| self.restrict(l, m))
            .collect();
        (0..3)
            .filter(|i| *i != t)
            .map(|i| {
                columns
                    .iter()
                    .map(|v| self.sub(&self.mul(&b[t], &v[i]), &self.mul(&b[i], &v[t])))
                    .collect()
            })
            .collect()
    }
    fn smooth(&self, q: &[Term]) -> bool {
        let basis = monomials(7);
        let mut rows = vec![];
        for i in 0..3 {
            for u in monomials(4) {
                let mut row = vec![zero(); basis.len()];
                for (m, c) in q {
                    if m[i] == 0 {
                        continue;
                    }
                    let mut w: [usize; 3] = from_fn(|j| m[j] + u[j]);
                    w[i] -= 1;
                    let j = basis.iter().position(|v| *v == w).unwrap();
                    row[j] = self.add(&row[j], &self.mul(c, &scalar(m[i].into())));
                }
                rows.push(row);
            }
        }
        self.rank(rows) == basis.len()
    }
}
fn monomials(n: usize) -> Vec<[usize; 3]> {
    (0..=n)
        .flat_map(|i| (0..=n - i).map(move |j| [i, j, n - i - j]))
        .collect()
}

fn fixture(large: bool) -> (Field, Vec<Term>, Vec<Line>) {
    let read = |file: &str| -> Value {
        let path = format!(
            "{}/../experiments/nist-333-transfer-20261120/artifacts/{file}.json",
            env!("CARGO_MANIFEST_DIR")
        );
        serde_json::from_slice(&std::fs::read(path).unwrap()).unwrap()
    };
    let (prime, g, raw) = if large {
        (
            "0xFFFFFFFF00000001000000000000000000000000FFFFFFFFFFFFFFFFFFFFFFFF",
            [
                "0xdad5606ffcd413458884e0fc1c45d0e45eb87d6e6c01c6cb57095a8ec0d6cc7a",
                "0xa5858faff0a3b9c724f071c5f67f97ee454f48451db9ee94301bb85e4334ed18",
                "0xefdde3b32872a9effcf3b94cbf73aa7b39f9683ece9121b9852167f4e3da609b",
            ],
            read("p256_full_bitangents"),
        )
    } else {
        (
            "0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF000000000000000000000001",
            [
                "0xB4050A850C04B3ABF54132565044B0B7D7BFD8BA270B39432355FFB4",
                "0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEFFFFFFFFFFFFFFFFFFFFFFFE",
                "0",
            ],
            read("p224_unlabelled_bitangents"),
        )
    };
    let p = number(prime);
    let f = Field {
        reduction: g.map(|s| (&p - number(s)) % &p),
        p,
    };
    let d = &raw["frobenius_descent"]["hilbert_90_descent"];
    let terms = if large {
        d["base_field_quartic"].clone()
    } else {
        read("p224_descended_quartic")["terms"].clone()
    };
    let q = terms
        .as_array()
        .unwrap()
        .iter()
        .map(|t| {
            let m: [usize; 3] = serde_json::from_value(t["exponents_xyz"].clone()).unwrap();
            assert_eq!(m.iter().sum::<usize>(), 4);
            (m, scalar(number(t["coefficient"].as_str().unwrap())))
        })
        .collect();
    let lines = raw["lines"]
        .as_array()
        .unwrap()
        .iter()
        .map(|row| {
            let l: Line = from_fn(|i| element(&row["coefficients"][i]));
            if !large {
                return l;
            }
            from_fn(|j| {
                (0..3).fold(zero(), |v, i| {
                    f.add(&v, &f.mul(&l[i], &element(&d["hilbert_90_matrix"][i][j])))
                })
            })
        })
        .collect();
    (f, q, lines)
}
fn verify(f: &Field, q: &[Term], ls: &[Line]) -> usize {
    let t = [N::default(), 1u8.into(), N::default()];
    let u = f.frob(&t);
    assert_ne!(u, t);
    assert_eq!(f.frob(&f.frob(&u)), t);
    assert!(f.smooth(q));
    assert_eq!(ls.len(), 28);
    let mut perm = vec![];
    let mut contact = vec![];
    for (i, l) in ls.iter().enumerate() {
        assert!(!ls[..i].iter().any(|r| f.proportional(l, r)), "duplicate");
        contact.push(f.contact(l, q));
        let image: Line = from_fn(|j| f.frob(&l[j]));
        perm.push(ls.iter().position(|r| f.proportional(&image, r)).unwrap());
    }
    let fixed: Vec<_> = (0..28).filter(|&i| perm[i] == i).collect();
    assert_eq!(fixed.len(), 1);
    let h = fixed[0];
    let conic =
        |ids: [usize; 4]| f.rank(ids.into_iter().flat_map(|i| contact[i].clone()).collect()) < 6;
    let mut triples = vec![];
    for i in 0..28 {
        let j = perm[i];
        let k = perm[j];
        assert_eq!(perm[k], i);
        if i < j && i < k {
            triples.push([i, j, k]);
        }
    }
    assert_eq!(triples.len(), 9);
    assert!((0..28)
        .filter(|&i| i != h && !triples[0].contains(&i))
        .any(|i| !conic([h, triples[0][0], triples[0][1], i])));
    triples
        .iter()
        .filter(|&&[i, j, k]| conic([h, i, j, k]))
        .count()
}
/// Return the number of syzygetic orbit tetrads for P-224 and P-256.
///
/// # Panics
/// If the repository fixtures are missing or fail the geometry checks.
pub fn orbit_counts() -> [usize; 2] {
    [false, true].map(|large| {
        let (f, q, ls) = fixture(large);
        verify(&f, &q, &ls)
    })
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn controls() {
        for large in [false, true] {
            let (f, mut q, mut ls) = fixture(large);
            let n = verify(&f, &q, &ls);
            assert_eq!(n, 9);
            ls.reverse();
            assert_eq!(verify(&f, &q, &ls), n);
            let mut bad = ls.clone();
            bad[1] = bad[0].clone();
            assert!(std::panic::catch_unwind(|| verify(&f, &q, &bad)).is_err());
            q[0].1 = f.add(&q[0].1, &one());
            assert!(std::panic::catch_unwind(|| verify(&f, &q, &ls)).is_err());
        }
    }
}
