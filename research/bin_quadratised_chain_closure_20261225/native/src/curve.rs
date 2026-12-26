//! Ordinary binary elliptic curve E_{a,b} / GF(2^n) : y^2 + x y = x^3 + a x^2 + b (b != 0),
//! exhaustive S_3 twist-exclusion census, and line-norm identity verification.

use crate::gf2n::{Gf, Rng};

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Pt {
    Inf,
    A(u64, u64),
}

#[derive(Clone, Copy, Debug)]
pub struct Curve {
    pub f: Gf,
    pub a: u64,
    pub b: u64,
}

impl Curve {
    pub fn on(&self, p: Pt) -> bool {
        match p {
            Pt::Inf => true,
            Pt::A(x, y) => {
                let f = &self.f;
                let x2 = f.sq(x);
                (f.sq(y) ^ f.mul(x, y)) == (f.mul(x2, x) ^ f.mul(self.a, x2) ^ self.b)
            }
        }
    }

    pub fn neg(&self, p: Pt) -> Pt {
        match p {
            Pt::Inf => Pt::Inf,
            Pt::A(x, y) => Pt::A(x, y ^ x),
        }
    }

    pub fn add(&self, p: Pt, q: Pt) -> Pt {
        let f = &self.f;
        match (p, q) {
            (Pt::Inf, _) => q,
            (_, Pt::Inf) => p,
            (Pt::A(x1, y1), Pt::A(x2, y2)) => {
                if x1 == x2 {
                    if (y1 ^ y2) == x1 || x1 == 0 {
                        return Pt::Inf;
                    }
                    let l = x1 ^ f.mul(y1, f.inv(x1));
                    let x3 = f.sq(l) ^ l ^ self.a;
                    let y3 = f.sq(x1) ^ f.mul(l ^ 1, x3);
                    return Pt::A(x3, y3);
                }
                let l = f.mul(y1 ^ y2, f.inv(x1 ^ x2));
                let x3 = f.sq(l) ^ l ^ x1 ^ x2 ^ self.a;
                let y3 = f.mul(l, x1 ^ x3) ^ x3 ^ y1;
                Pt::A(x3, y3)
            }
        }
    }

    /// Abscissa x != 0 lies on E_{a,b} (rather than on its quadratic twist) iff
    /// Tr(x + a + b / x^2) = 0.
    pub fn x_on_curve(&self, x: u64) -> bool {
        let f = &self.f;
        x != 0 && f.trace(x ^ self.a ^ f.mul(self.b, f.inv(f.sq(x)))) == 0
    }

    pub fn lift(&self, x: u64) -> Option<Pt> {
        if !self.x_on_curve(x) {
            return None;
        }
        let f = &self.f;
        let z = f.half_trace(x ^ self.a ^ f.mul(self.b, f.inv(f.sq(x))));
        Some(Pt::A(x, f.mul(x, z)))
    }

    pub fn random_point(&self, rng: &mut Rng) -> Pt {
        for _ in 0..8192 {
            if let Some(p) = self.lift(rng.nonzero(&self.f)) {
                return if rng.next_u64() & 1 == 1 { self.neg(p) } else { p };
            }
        }
        panic!("failed to sample random point on E_{{{},{}}}/GF(2^{})", self.a, self.b, self.f.n);
    }

    /// Classical binary Semaev summation polynomial S_3(x_1, x_2, x_3) = e_2^2 + e_3 + b.
    pub fn s3(&self, x1: u64, x2: u64, x3: u64) -> u64 {
        let f = &self.f;
        let e2 = f.mul(x1, x2) ^ f.mul(x1, x3) ^ f.mul(x2, x3);
        f.sq(e2) ^ f.mul(f.mul(x1, x2), x3) ^ self.b
    }
}

#[derive(Clone, Debug)]
pub struct CensusRow {
    pub n: u32,
    pub a: u64,
    pub b: u64,
    pub triples: u64,
    pub all_on_e_trace_zero: u64,
    pub all_on_twist_trace_one: u64,
    pub mixed_triples: u64,
    pub trace_mismatches: u64,
    pub lift_checked: u64,
    pub lift_ok: u64,
    pub line_norm_checked: u64,
    pub line_norm_ok: u64,
}

/// Exhaustive S_3 root-triple census over GF(2^n): classifies every unordered pair
/// 0 < x1 < x2 < 2^n and nonzero root x3 of S_3(x1, x2, X) = 0.
pub fn run_exhaustive_census(
    c: &Curve,
    lift_stride: u64,
    line_norm_samples: u64,
    rng: &mut Rng,
) -> CensusRow {
    let f = &c.f;
    let top = 1usize << f.n;
    // Exact field-element lookup tables (top <= 2048 for n <= 11), bit-identical to direct calls.
    let mut sq_tab = vec![0u64; top];
    let mut inv_tab = vec![0u64; top];
    let mut tr_tab = vec![0u8; top];
    let mut ht_tab = vec![0u64; top];
    let mut on_tab = vec![false; top];
    for x in 0..top {
        let xu = x as u64;
        sq_tab[x] = f.sq(xu);
        tr_tab[x] = f.trace(xu) as u8;
        ht_tab[x] = f.half_trace(xu);
        if x > 0 {
            inv_tab[x] = f.inv(xu);
            on_tab[x] = c.x_on_curve(xu);
        }
    }

    let mut triples = 0u64;
    let mut all_on_e_trace_zero = 0u64;
    let mut all_on_twist_trace_one = 0u64;
    let mut mixed_triples = 0u64;
    let mut trace_mismatches = 0u64;
    let mut lift_checked = 0u64;
    let mut lift_ok = 0u64;

    for x1 in 1..top {
        let s1 = sq_tab[x1];
        let on1 = u8::from(on_tab[x1]);
        for x2 in (x1 + 1)..top {
            let s2 = sq_tab[x2];
            let ca = s1 ^ s2;
            let cb = f.mul(x1 as u64, x2 as u64);
            let cc = f.mul(s1, s2) ^ c.b;
            let rhs = f.mul(f.mul(ca, cc), inv_tab[sq_tab[cb as usize] as usize]);
            if tr_tab[rhs as usize] != 0 {
                continue;
            }
            let z = ht_tab[rhs as usize];
            let scale = f.mul(cb, inv_tab[ca as usize]);
            let on12 = on1 + u8::from(on_tab[x2]);
            for x3 in [f.mul(scale, z), f.mul(scale, z ^ 1)] {
                if x3 == 0 {
                    continue;
                }
                let on = on12 + u8::from(on_tab[x3 as usize]);
                let trace_zero = tr_tab[((x1 as u64) ^ (x2 as u64) ^ x3 ^ c.a) as usize] == 0;
                triples += 1;
                match (on, trace_zero) {
                    (3, true) => all_on_e_trace_zero += 1,
                    (0, false) => all_on_twist_trace_one += 1,
                    (1 | 2, _) => mixed_triples += 1,
                    _ => trace_mismatches += 1,
                }
                if on == 3 && triples.is_multiple_of(lift_stride) {
                    lift_checked += 1;
                    let p1 = c.lift(x1 as u64).expect("on-curve x1 lifts");
                    let p2 = c.lift(x2 as u64).expect("on-curve x2 lifts");
                    let hit = [c.add(p1, p2), c.add(p1, c.neg(p2))]
                        .iter()
                        .any(|s| matches!(s, Pt::A(x, _) if *x == x3));
                    if hit {
                        lift_ok += 1;
                    }
                }
            }
        }
    }

    let mut line_norm_ok = 0u64;
    for _ in 0..line_norm_samples {
        let mut verified = false;
        for _ in 0..256 {
            let p1 = c.random_point(rng);
            let p2 = c.random_point(rng);
            let (Pt::A(xa, ya), Pt::A(xb, yb)) = (p1, p2) else {
                continue;
            };
            if xa == xb || xa == 0 || xb == 0 {
                continue;
            }
            let Pt::A(xu, _) = c.add(p1, p2) else {
                continue;
            };
            if xu == 0 {
                continue;
            }
            let lam = f.mul(ya ^ yb, f.inv(xa ^ xb));
            let nu = ya ^ f.mul(lam, xa);
            let e1 = xa ^ xb ^ xu;
            let e2 = f.mul(xa, xb) ^ f.mul(xa, xu) ^ f.mul(xb, xu);
            let e3 = f.mul(f.mul(xa, xb), xu);
            let w = f.mul(xa, xb);
            let phi_w = w ^ f.mul(xa ^ xb, xu);
            let ok = e1 == (f.sq(lam) ^ lam ^ c.a)
                && e2 == nu
                && e3 == (f.sq(nu) ^ c.b)
                && c.s3(xa, xb, xu) == 0
                && f.trace(e1 ^ c.a) == 0
                && phi_w == e2
                && (phi_w ^ f.mul(xa ^ xb, xu)) == w;
            verified = ok;
            break;
        }
        if verified {
            line_norm_ok += 1;
        }
    }

    CensusRow {
        n: f.n,
        a: c.a,
        b: c.b,
        triples,
        all_on_e_trace_zero,
        all_on_twist_trace_one,
        mixed_triples,
        trace_mismatches,
        lift_checked,
        lift_ok,
        line_norm_checked: line_norm_samples,
        line_norm_ok,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::gf2n::field;

    #[test]
    fn exhaustive_n7_census_has_zero_mixed_and_exact_line_norm() {
        let f = field(7);
        let c = Curve { f, a: 0, b: 1 };
        let mut rng = Rng(42);
        let row = run_exhaustive_census(&c, 17, 200, &mut rng);
        assert!(row.triples > 7_000);
        assert_eq!(row.mixed_triples, 0);
        assert_eq!(row.trace_mismatches, 0);
        assert_eq!(row.lift_ok, row.lift_checked);
        assert_eq!(row.line_norm_ok, 200);
    }
}
