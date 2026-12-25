//! Symmetric inclusion-exclusion in K[u,v,r]/Q adjoined a cubic root.
//! A triple stores the coefficients of 1,T,T^2 modulo H(T).
use super::*;
use std::cmp::Reverse;

type Triple = [P; 3];
struct Ring {
    p: u64,
    lm: Exp,
    tail: P, // the normal form of lm
}

impl Ring {
    fn new(q: &P, p: u64) -> Self {
        let mut tail = q.clone();
        let lm = *q.keys().max_by_key(|m| order(m)).unwrap();
        let inv = gb::invmod(tail.remove(&lm).unwrap(), p);
        Self {
            p,
            lm,
            tail: scale(&tail, neg(inv, p), p),
        }
    }
    // The key orders the work list by grevlex. Reductions strictly decrease it,
    // so a term is processed at most once, even with cancellations.
    fn reduce(&self, f: P) -> P {
        let mut todo: BTreeMap<_, _> = f.into_iter().map(|(m, c)| (order(&m), c)).collect();
        let mut out = P::new();
        while let Some(((d, Reverse(k), Reverse(j)), c)) = todo.pop_last() {
            let m = [d - k - j, j, k];
            if !divides(self.lm, m) {
                out.insert(m, c);
                continue;
            }
            for (e, &t) in &self.tail {
                let key = order(&std::array::from_fn(|i| m[i] - self.lm[i] + e[i]));
                let v = mulmod(c, t, self.p);
                if let Some(prev) = todo.remove(&key) {
                    let a = addmod(prev, v, self.p);
                    if a != 0 {
                        todo.insert(key, a);
                    }
                } else {
                    todo.insert(key, v);
                }
            }
        }
        out
    }
    fn times(&self, f: &P, g: &P) -> P {
        self.reduce(mul(f, g, self.p))
    }
    // Multiplication by T, u-T, or T^2-uT+v, respectively.
    fn step(&self, a: &Triple, op: usize) -> Triple {
        let [x, y, z] = a;
        let p = self.p;
        let shift = |f: &P, i: usize| -> P {
            f.iter()
                .map(|(&e, &c)| {
                    let mut m = e;
                    m[i] += 1;
                    (m, c)
                })
                .collect()
        };
        let b = match op {
            0 => [
                shift(z, 2),
                sub(x, &shift(z, 1), p),
                sum(y, &shift(z, 0), p),
            ],
            1 => [
                sub(&shift(x, 0), &shift(z, 2), p),
                sub(&sum(&shift(y, 0), &shift(z, 1), p), x, p),
                scale(y, p - 1, p),
            ],
            2 => [
                sum(&shift(x, 1), &shift(y, 2), p),
                sub(&shift(z, 2), &shift(x, 0), p),
                x.clone(),
            ],
            _ => unreachable!(),
        };
        b.map(|f| self.reduce(f))
    }
    fn trace(&self, a: &Triple) -> P {
        // Power sums 3, u, u^2 - 2v. Valid also in characteristics 2 and 3.
        let p = self.p;
        let h = sub(&mul(&var(0), &var(0), p), &scale(&var(1), 2 % p, p), p);
        self.reduce(sum(
            &sum(&scale(&a[0], 3 % p, p), &mul(&a[1], &var(0), p), p),
            &mul(&a[2], &h, p),
            p,
        ))
    }
    // First column of the adjugate, and determinant. No divisions by
    // P(T), which can be a zero divisor, or by differences of roots.
    fn adj_norm(&self, a: &Triple) -> (Triple, P) {
        let b = self.step(a, 0);
        let c = self.step(&b, 0);
        let cols = [a, &b, &c];
        let adj = std::array::from_fn(|i| {
            let (j, k) = ((i + 1) % 3, (i + 2) % 3);
            // adj[i,0] is the cofactor at row 0, column i.
            sub(
                &self.times(&cols[j][1], &cols[k][2]),
                &self.times(&cols[k][1], &cols[j][2]),
                self.p,
            )
        });
        let det = cols.iter().zip(&adj).fold(P::new(), |acc, (col, f)| {
            sum(&acc, &self.times(&col[0], f), self.p)
        });
        (adj, det)
    }
}

#[test]
fn companion_adjugate() {
    // T times (T²-uT+v) equals r, even in small characteristic.
    for p in [2, 3, 5, 7] {
        let ring = Ring::new(&P::from([([0, 0, 4], 1)]), p);
        let (adj, norm) = ring.adj_norm(&[P::new(), con(1), P::new()]);
        assert_eq!(adj, [var(1), scale(&var(0), p - 1, p), con(1)]);
        assert_eq!(norm, var(2));
    }
}

// On the branch labelled by root x the corresponding adjugate value
// is the product of (y-d)(z-d) over the domain. Each factor is sparse.
fn factored_pair(ring: &Ring, domain: &[u64]) -> (Triple, P) {
    let p = ring.p;
    let mut b = [con(1), P::new(), P::new()];
    let mut norm = con(1);
    for &d in domain {
        let yz = ring.step(&b, 2);
        let sum_yz = ring.step(&b, 1);
        let dd = mulmod(d, d, p);
        b = std::array::from_fn(|i| {
            sum(
                &sub(&yz[i], &scale(&sum_yz[i], d, p), p),
                &scale(&b[i], dd, p),
                p,
            )
        });
        norm = ring.times(&norm, &scale(&h(d, p), p - 1, p));
    }
    (b, norm)
}

pub fn solve(
    domain: &[u64],
    q: &P,
    p: u64,
    cols: &[Exp],
    cost: &mut Stages,
    factored: bool,
) -> Vec<Poly> {
    let w = domain.len();
    let ring = Ring::new(q, p);
    let mut a = [con(1), P::new(), P::new()];
    for &d in domain {
        let next = ring.step(&a, 0);
        a = std::array::from_fn(|i| sub(&next[i], &scale(&a[i], d, p), p));
    }
    let (mut adj, norm) = if factored {
        factored_pair(&ring, domain)
    } else {
        ring.adj_norm(&a)
    };
    cost.record("root_product");
    let mut pairs = Vec::new();
    for k in 0..=w {
        pairs.push(ring.trace(&adj));
        if k < w {
            adj = ring.step(&adj, 0);
        }
    }
    cost.record("pair_trace");
    let mut tails = BTreeMap::new();
    // Walk the triangle. Keep traces only for degree-w heads outside (lm).
    for (k, pair) in pairs.iter().enumerate() {
        let mut b = a.clone();
        for j in 0..=w - k {
            let i = w - j - k;
            let m = [i as u32, j as u32, k as u32];
            if !divides(ring.lm, m) {
                let mut t = ring.trace(&b);
                if i == 0 {
                    t = sub(&t, pair, p);
                }
                if k == w {
                    t = sum(&t, &norm, p);
                }
                assert_eq!(t.remove(&m), Some(1));
                assert!(t
                    .keys()
                    .all(|e| degree(e) < w as u32 && !divides(ring.lm, *e)));
                tails.insert(m, t);
            }
            if j < w - k {
                b = ring.step(&b, 1);
            }
        }
        if k < w {
            a = ring.step(&a, 2);
        }
    }
    cost.record("degree_w");
    let mut out = vec![ordered(ring.lm, scale(&ring.tail, p - 1, p))];
    for m in cols {
        if let Some(t) = tails.remove(m) {
            out.push(ordered(*m, t));
        }
    }
    assert!(tails.is_empty());
    assert_eq!(out.len(), 4 * w - 1);
    cost.record("emit");
    out
}
