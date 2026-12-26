#![forbid(unsafe_code)]

use std::collections::BTreeSet;
use std::env;
use std::fs;
use std::time::Instant;

// ---------------------------------------------------------------------------
// Deterministic PRNG: SplitMix64
// ---------------------------------------------------------------------------
struct Rng(u64);
impl Rng {
    fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e3779b97f4a7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
        z ^ (z >> 31)
    }
    fn next_mod(&mut self, m: u8) -> u8 {
        (self.next_u64() % (m as u64)) as u8
    }
}

// ---------------------------------------------------------------------------
// Prime field F_q (q in {2, 3, 5, 7}) + extensions F_{q^2}, F_{q^3}
// ---------------------------------------------------------------------------
#[derive(Clone, Copy)]
struct Fq {
    q: u8,
    // Precomputed tables for speed
    add: [[u8; 7]; 7],
    sub: [[u8; 7]; 7],
    mul: [[u8; 7]; 7],
    inv: [u8; 7],
    // Irreducible quadratic x^2 + p2_1 x + p2_0
    p2: [u8; 2],
    // Irreducible cubic x^3 + p3_2 x^2 + p3_1 x + p3_0
    p3: [u8; 3],
}

impl Fq {
    fn new(q: u8) -> Self {
        let mut add = [[0u8; 7]; 7];
        let mut sub = [[0u8; 7]; 7];
        let mut mul = [[0u8; 7]; 7];
        let mut inv = [0u8; 7];
        for a in 0..q {
            for b in 0..q {
                add[a as usize][b as usize] = (a + b) % q;
                sub[a as usize][b as usize] = (a + q - b) % q;
                mul[a as usize][b as usize] = (a * b) % q;
            }
            if a != 0 {
                for b in 1..q {
                    if (a * b) % q == 1 {
                        inv[a as usize] = b;
                        break;
                    }
                }
            }
        }
        // p2 = [c0, c1] for x^2 + c1*x + c0
        // p3 = [c0, c1, c2] for x^3 + c2*x^2 + c1*x + c0
        let (p2, p3) = match q {
            2 => ([1, 1], [1, 1, 0]), // x^2+x+1, x^3+x+1
            3 => ([1, 0], [1, 2, 0]), // x^2+1, x^3+2x+1
            5 => ([2, 0], [2, 3, 0]), // x^2+2, x^3+3x+2
            7 => ([1, 0], [2, 3, 0]), // x^2+1, x^3+3x+2
            _ => panic!("unsupported q={q}"),
        };
        Self { q, add, sub, mul, inv, p2, p3 }
    }

    #[inline(always)]
    fn a(&self, x: u8, y: u8) -> u8 { self.add[x as usize][y as usize] }
    #[inline(always)]
    fn s(&self, x: u8, y: u8) -> u8 { self.sub[x as usize][y as usize] }
    #[inline(always)]
    fn m(&self, x: u8, y: u8) -> u8 { self.mul[x as usize][y as usize] }
    #[inline(always)]
    fn i(&self, x: u8) -> u8 { self.inv[x as usize] }
    #[inline(always)]
    fn neg(&self, x: u8) -> u8 { if x == 0 { 0 } else { self.q - x } }

    fn pow(&self, mut b: u8, mut e: u32) -> u8 {
        let mut r = 1u8;
        while e > 0 {
            if e & 1 == 1 { r = self.m(r, b); }
            b = self.m(b, b);
            e >>= 1;
        }
        r
    }

    #[cfg(test)]
    fn is_irreducible_deg2(&self, c0: u8, c1: u8) -> bool {
        for x in 0..self.q {
            let v = self.a(self.a(self.m(x, x), self.m(c1, x)), c0);
            if v == 0 { return false; }
        }
        true
    }

    #[cfg(test)]
    fn is_irreducible_deg3(&self, c0: u8, c1: u8, c2: u8) -> bool {
        for x in 0..self.q {
            let x2 = self.m(x, x);
            let x3 = self.m(x2, x);
            let v = self.a(self.a(self.a(x3, self.m(c2, x2)), self.m(c1, x)), c0);
            if v == 0 { return false; }
        }
        true
    }

    // F_{q^2} arithmetic on [u8; 2]
    #[inline(always)]
    fn a2(&self, x: [u8; 2], y: [u8; 2]) -> [u8; 2] {
        [self.a(x[0], y[0]), self.a(x[1], y[1])]
    }
    #[inline(always)]
    fn m2(&self, x: [u8; 2], y: [u8; 2]) -> [u8; 2] {
        let c0 = self.m(x[0], y[0]);
        let c1 = self.a(self.m(x[0], y[1]), self.m(x[1], y[0]));
        let c2 = self.m(x[1], y[1]);
        let r0 = self.s(c0, self.m(c2, self.p2[0]));
        let r1 = self.s(c1, self.m(c2, self.p2[1]));
        [r0, r1]
    }

    // F_{q^3} arithmetic on [u8; 3]
    #[inline(always)]
    fn a3(&self, x: [u8; 3], y: [u8; 3]) -> [u8; 3] {
        [self.a(x[0], y[0]), self.a(x[1], y[1]), self.a(x[2], y[2])]
    }
    #[inline(always)]
    fn s3(&self, x: [u8; 3], y: [u8; 3]) -> [u8; 3] {
        [self.s(x[0], y[0]), self.s(x[1], y[1]), self.s(x[2], y[2])]
    }
    #[inline(always)]
    fn m3(&self, x: [u8; 3], y: [u8; 3]) -> [u8; 3] {
        let c0 = self.m(x[0], y[0]);
        let c1 = self.a(self.m(x[0], y[1]), self.m(x[1], y[0]));
        let c2 = self.a(self.a(self.m(x[0], y[2]), self.m(x[1], y[1])), self.m(x[2], y[0]));
        let mut c3 = self.a(self.m(x[1], y[2]), self.m(x[2], y[1]));
        let c4 = self.m(x[2], y[2]);
        // Reduce c4 * t^4 using t^3 = -p3_2 t^2 - p3_1 t - p3_0
        let mut r0 = c0;
        let mut r1 = c1;
        let mut r2 = c2;
        if c4 != 0 {
            c3 = self.s(c3, self.m(c4, self.p3[2]));
            r2 = self.s(r2, self.m(c4, self.p3[1]));
            r1 = self.s(r1, self.m(c4, self.p3[0]));
        }
        if c3 != 0 {
            r2 = self.s(r2, self.m(c3, self.p3[2]));
            r1 = self.s(r1, self.m(c3, self.p3[1]));
            r0 = self.s(r0, self.m(c3, self.p3[0]));
        }
        [r0, r1, r2]
    }
    fn pow3(&self, mut b: [u8; 3], mut e: u32) -> [u8; 3] {
        let mut r = [1u8, 0, 0];
        while e > 0 {
            if e & 1 == 1 { r = self.m3(r, b); }
            b = self.m3(b, b);
            e >>= 1;
        }
        r
    }
    fn inv3(&self, x: [u8; 3]) -> [u8; 3] {
        let q3 = (self.q as u32).pow(3);
        self.pow3(x, q3 - 2)
    }

    fn fq3_elems(&self) -> Vec<[u8; 3]> {
        let mut out = Vec::with_capacity((self.q as usize).pow(3));
        for c in 0..self.q {
            for b in 0..self.q {
                for a in 0..self.q {
                    out.push([a, b, c]);
                }
            }
        }
        out
    }

    fn fq2_elems(&self) -> Vec<[u8; 2]> {
        let mut out = Vec::with_capacity((self.q as usize).pow(2));
        for b in 0..self.q {
            for a in 0..self.q {
                out.push([a, b]);
            }
        }
        out
    }
}

// ---------------------------------------------------------------------------
// Precomputed F_{q^3} lookup tables for fast point-counting & homology search
// ---------------------------------------------------------------------------
struct Fq3Table {
    q: u8,
    n: usize,
    // Packed arithmetic tables (only built for q <= 7; n <= 343)
    add: Vec<u16>,
    sub: Vec<u16>,
    mul: Vec<u16>,
    inv: Vec<u16>,
    sq: Vec<u16>,
    cube: Vec<u16>,
    pow4: Vec<u16>,
    // Index of base-field element k in 0..q
    base: [u16; 7],
    // Quadratic character (for odd q): 0 -> 0, square -> 1, non-square -> 2
    chi: Vec<u8>,
}

impl Fq3Table {
    fn new(f: &Fq) -> Self {
        let elems = f.fq3_elems();
        let n = elems.len();
        let idx = |e: [u8; 3]| -> u16 {
            (e[0] as u16) + (f.q as u16) * (e[1] as u16) + (f.q as u16) * (f.q as u16) * (e[2] as u16)
        };
        let mut add = vec![0u16; n * n];
        let mut sub = vec![0u16; n * n];
        let mut mul = vec![0u16; n * n];
        let mut inv = vec![0u16; n];
        let mut sq = vec![0u16; n];
        let mut cube = vec![0u16; n];
        let mut pow4 = vec![0u16; n];
        let mut chi = vec![2u8; n];
        chi[0] = 0;
        for i in 0..n {
            let a = elems[i];
            if i != 0 {
                inv[i] = idx(f.inv3(a));
            }
            let a2 = f.m3(a, a);
            let a3 = f.m3(a2, a);
            let a4 = f.m3(a2, a2);
            let si = idx(a2);
            sq[i] = si;
            cube[i] = idx(a3);
            pow4[i] = idx(a4);
            if i != 0 {
                chi[si as usize] = 1;
            }
            for j in 0..n {
                let b = elems[j];
                add[i * n + j] = idx(f.a3(a, b));
                sub[i * n + j] = idx(f.s3(a, b));
                mul[i * n + j] = idx(f.m3(a, b));
            }
        }
        let mut base = [0u16; 7];
        for k in 0..f.q {
            base[k as usize] = k as u16;
        }
        Self { q: f.q, n, add, sub, mul, inv, sq, cube, pow4, base, chi }
    }

    #[inline(always)]
    fn a(&self, x: u16, y: u16) -> u16 { self.add[x as usize * self.n + y as usize] }
    #[inline(always)]
    fn s(&self, x: u16, y: u16) -> u16 { self.sub[x as usize * self.n + y as usize] }
    #[inline(always)]
    fn m(&self, x: u16, y: u16) -> u16 { self.mul[x as usize * self.n + y as usize] }
}

// ---------------------------------------------------------------------------
// Monomials for plane quartic F(X, Y, Z)
// 0: X^4, 1: X^3Y, 2: X^3Z, 3: X^2Y^2, 4: X^2YZ, 5: X^2Z^2,
// 6: XY^3, 7: XY^2Z, 8: XYZ^2, 9: XZ^3,
// 10: Y^4, 11: Y^3Z, 12: Y^2Z^2, 13: YZ^3, 14: Z^4
// ---------------------------------------------------------------------------
const MONO_EXPS: [(u8, u8, u8); 15] = [
    (4,0,0), (3,1,0), (3,0,1), (2,2,0), (2,1,1), (2,0,2),
    (1,3,0), (1,2,1), (1,1,2), (1,0,3),
    (0,4,0), (0,3,1), (0,2,2), (0,1,3), (0,0,4),
];

type Quartic = [u8; 15];

fn eval_q_fq(f: &Fq, c: &Quartic, x: u8, y: u8, z: u8) -> u8 {
    let x2 = f.m(x, x); let x3 = f.m(x2, x); let x4 = f.m(x2, x2);
    let y2 = f.m(y, y); let y3 = f.m(y2, y); let y4 = f.m(y2, y2);
    let z2 = f.m(z, z); let z3 = f.m(z2, z); let z4 = f.m(z2, z2);
    let mut s = f.m(c[0], x4);
    s = f.a(s, f.m(c[1], f.m(x3, y)));
    s = f.a(s, f.m(c[2], f.m(x3, z)));
    s = f.a(s, f.m(c[3], f.m(x2, y2)));
    s = f.a(s, f.m(c[4], f.m(x2, f.m(y, z))));
    s = f.a(s, f.m(c[5], f.m(x2, z2)));
    s = f.a(s, f.m(c[6], f.m(x, y3)));
    s = f.a(s, f.m(c[7], f.m(x, f.m(y2, z))));
    s = f.a(s, f.m(c[8], f.m(x, f.m(y, z2))));
    s = f.a(s, f.m(c[9], f.m(x, z3)));
    s = f.a(s, f.m(c[10], y4));
    s = f.a(s, f.m(c[11], f.m(y3, z)));
    s = f.a(s, f.m(c[12], f.m(y2, z2)));
    s = f.a(s, f.m(c[13], f.m(y, z3)));
    s = f.a(s, f.m(c[14], z4));
    s
}

fn grad_q_fq(f: &Fq, c: &Quartic, x: u8, y: u8, z: u8) -> (u8, u8, u8) {
    let mut xp = [1u8; 5];
    let mut yp = [1u8; 5];
    let mut zp = [1u8; 5];
    for k in 1..=4 {
        xp[k] = f.m(xp[k - 1], x);
        yp[k] = f.m(yp[k - 1], y);
        zp[k] = f.m(zp[k - 1], z);
    }
    let mut gx = 0u8; let mut gy = 0u8; let mut gz = 0u8;
    for (i, &(a, b, d)) in MONO_EXPS.iter().enumerate() {
        let ci = c[i];
        if ci == 0 { continue; }
        if a > 0 {
            let coeff = f.m(ci, a % f.q);
            gx = f.a(gx, f.m(coeff, f.m(xp[(a - 1) as usize], f.m(yp[b as usize], zp[d as usize]))));
        }
        if b > 0 {
            let coeff = f.m(ci, b % f.q);
            gy = f.a(gy, f.m(coeff, f.m(xp[a as usize], f.m(yp[(b - 1) as usize], zp[d as usize]))));
        }
        if d > 0 {
            let coeff = f.m(ci, d % f.q);
            gz = f.a(gz, f.m(coeff, f.m(xp[a as usize], f.m(yp[b as usize], zp[(d - 1) as usize]))));
        }
    }
    (gx, gy, gz)
}

fn eval_q_fq2(f: &Fq, c: &Quartic, x: [u8; 2], y: [u8; 2], z: [u8; 2]) -> [u8; 2] {
    let mut xp = [[1u8, 0]; 5];
    let mut yp = [[1u8, 0]; 5];
    let mut zp = [[1u8, 0]; 5];
    for k in 1..=4 {
        xp[k] = f.m2(xp[k - 1], x);
        yp[k] = f.m2(yp[k - 1], y);
        zp[k] = f.m2(zp[k - 1], z);
    }
    let mut s = [0u8, 0];
    for (i, &(a, b, d)) in MONO_EXPS.iter().enumerate() {
        let ci = c[i];
        if ci == 0 { continue; }
        let t = f.m2(xp[a as usize], f.m2(yp[b as usize], zp[d as usize]));
        s = f.a2(s, [f.m(ci, t[0]), f.m(ci, t[1])]);
    }
    s
}

fn grad_q_fq2(f: &Fq, c: &Quartic, x: [u8; 2], y: [u8; 2], z: [u8; 2]) -> ([u8; 2], [u8; 2], [u8; 2]) {
    let mut xp = [[1u8, 0]; 5];
    let mut yp = [[1u8, 0]; 5];
    let mut zp = [[1u8, 0]; 5];
    for k in 1..=4 {
        xp[k] = f.m2(xp[k - 1], x);
        yp[k] = f.m2(yp[k - 1], y);
        zp[k] = f.m2(zp[k - 1], z);
    }
    let mut gx = [0u8, 0]; let mut gy = [0u8, 0]; let mut gz = [0u8, 0];
    for (i, &(a, b, d)) in MONO_EXPS.iter().enumerate() {
        let ci = c[i];
        if ci == 0 { continue; }
        if a > 0 {
            let co = f.m(ci, a % f.q);
            let t = f.m2(xp[(a - 1) as usize], f.m2(yp[b as usize], zp[d as usize]));
            gx = f.a2(gx, [f.m(co, t[0]), f.m(co, t[1])]);
        }
        if b > 0 {
            let co = f.m(ci, b % f.q);
            let t = f.m2(xp[a as usize], f.m2(yp[(b - 1) as usize], zp[d as usize]));
            gy = f.a2(gy, [f.m(co, t[0]), f.m(co, t[1])]);
        }
        if d > 0 {
            let co = f.m(ci, d % f.q);
            let t = f.m2(xp[a as usize], f.m2(yp[b as usize], zp[(d - 1) as usize]));
            gz = f.a2(gz, [f.m(co, t[0]), f.m(co, t[1])]);
        }
    }
    (gx, gy, gz)
}

// Fast smooth check over P^2(F_q) and P^2(F_{q^2}) (plus F_{q^3} check when needed)
fn count_and_smooth_fq(f: &Fq, c: &Quartic) -> Option<(i64, Vec<[u8; 3]>)> {
    let mut pts = Vec::new();
    let check_pt = |x: u8, y: u8, z: u8, pts: &mut Vec<[u8; 3]>| -> bool {
        if eval_q_fq(f, c, x, y, z) == 0 {
            let (gx, gy, gz) = grad_q_fq(f, c, x, y, z);
            if gx == 0 && gy == 0 && gz == 0 {
                return false;
            }
            pts.push([x, y, z]);
        }
        true
    };
    for y in 0..f.q {
        for x in 0..f.q {
            if !check_pt(x, y, 1, &mut pts) { return None; }
        }
    }
    for x in 0..f.q {
        if !check_pt(x, 1, 0, &mut pts) { return None; }
    }
    if !check_pt(1, 0, 0, &mut pts) { return None; }
    Some((pts.len() as i64, pts))
}

fn count_and_smooth_fq2(f: &Fq, c: &Quartic) -> Option<i64> {
    let elems = f.fq2_elems();
    let mut cnt = 0i64;
    let check_pt = |x: [u8; 2], y: [u8; 2], z: [u8; 2], cnt: &mut i64| -> bool {
        if eval_q_fq2(f, c, x, y, z) == [0, 0] {
            let (gx, gy, gz) = grad_q_fq2(f, c, x, y, z);
            if gx == [0, 0] && gy == [0, 0] && gz == [0, 0] {
                return false;
            }
            *cnt += 1;
        }
        true
    };
    for &y in &elems {
        for &x in &elems {
            if !check_pt(x, y, [1, 0], &mut cnt) { return None; }
        }
    }
    for &x in &elems {
        if !check_pt(x, [1, 0], [0, 0], &mut cnt) { return None; }
    }
    if !check_pt([1, 0], [0, 0], [0, 0], &mut cnt) { return None; }
    Some(cnt)
}

fn count_and_smooth_fq3(f: &Fq, t: &Fq3Table, c: &Quartic) -> Option<i64> {
    let mut cnt = 0i64;
    let cb: [u16; 15] = {
        let mut arr = [0u16; 15];
        for i in 0..15 { arr[i] = t.base[c[i] as usize]; }
        arr
    };
    let n = t.n as u16;
    let check_pt = |x: u16, y: u16, z: u16, cnt: &mut i64| -> bool {
        let x2 = t.sq[x as usize];
        let x3 = t.cube[x as usize];
        let x4 = t.pow4[x as usize];
        let y2 = t.sq[y as usize];
        let y3 = t.cube[y as usize];
        let y4 = t.pow4[y as usize];
        let z2 = t.sq[z as usize];
        let z3 = t.cube[z as usize];
        let z4 = t.pow4[z as usize];
        let yz = t.m(y, z);
        let y2z = t.m(y2, z);
        let yz2 = t.m(y, z2);
        let mut val = t.m(cb[0], x4);
        if cb[1] != 0 { val = t.a(val, t.m(cb[1], t.m(x3, y))); }
        if cb[2] != 0 { val = t.a(val, t.m(cb[2], t.m(x3, z))); }
        if cb[3] != 0 { val = t.a(val, t.m(cb[3], t.m(x2, y2))); }
        if cb[4] != 0 { val = t.a(val, t.m(cb[4], t.m(x2, yz))); }
        if cb[5] != 0 { val = t.a(val, t.m(cb[5], t.m(x2, z2))); }
        if cb[6] != 0 { val = t.a(val, t.m(cb[6], t.m(x, y3))); }
        if cb[7] != 0 { val = t.a(val, t.m(cb[7], t.m(x, y2z))); }
        if cb[8] != 0 { val = t.a(val, t.m(cb[8], t.m(x, yz2))); }
        if cb[9] != 0 { val = t.a(val, t.m(cb[9], t.m(x, z3))); }
        if cb[10] != 0 { val = t.a(val, t.m(cb[10], y4)); }
        if cb[11] != 0 { val = t.a(val, t.m(cb[11], t.m(y3, z))); }
        if cb[12] != 0 { val = t.a(val, t.m(cb[12], t.m(y2, z2))); }
        if cb[13] != 0 { val = t.a(val, t.m(cb[13], t.m(y, z3))); }
        if cb[14] != 0 { val = t.a(val, t.m(cb[14], z4)); }
        if val == 0 {
            // Check gradient
            let mut gx = 0u16; let mut gy = 0u16; let mut gz = 0u16;
            let xp = [1u16, x, x2, x3, x4];
            let yp = [1u16, y, y2, y3, y4];
            let zp = [1u16, z, z2, z3, z4];
            for (i, &(a, b, d)) in MONO_EXPS.iter().enumerate() {
                let ci = c[i];
                if ci == 0 { continue; }
                if a > 0 {
                    let co = t.base[f.m(ci, a % f.q) as usize];
                    if co != 0 {
                        let m = t.m(xp[(a - 1) as usize], t.m(yp[b as usize], zp[d as usize]));
                        gx = t.a(gx, t.m(co, m));
                    }
                }
                if b > 0 {
                    let co = t.base[f.m(ci, b % f.q) as usize];
                    if co != 0 {
                        let m = t.m(xp[a as usize], t.m(yp[(b - 1) as usize], zp[d as usize]));
                        gy = t.a(gy, t.m(co, m));
                    }
                }
                if d > 0 {
                    let co = t.base[f.m(ci, d % f.q) as usize];
                    if co != 0 {
                        let m = t.m(xp[a as usize], t.m(yp[b as usize], zp[(d - 1) as usize]));
                        gz = t.a(gz, t.m(co, m));
                    }
                }
            }
            if gx == 0 && gy == 0 && gz == 0 {
                return false;
            }
            *cnt += 1;
        }
        true
    };
    for y in 0..n {
        for x in 0..n {
            if !check_pt(x, y, 1, &mut cnt) { return None; }
        }
    }
    for x in 0..n {
        if !check_pt(x, 1, 0, &mut cnt) { return None; }
    }
    if !check_pt(1, 0, 0, &mut cnt) { return None; }
    Some(cnt)
}

fn newton_a1_a2_a3(q: i64, n1: i64, n2: i64, n3: i64) -> Option<(i64, i64, i64)> {
    let s1 = q + 1 - n1;
    let s2 = q * q + 1 - n2;
    let s3 = q * q * q + 1 - n3;
    let a1 = -s1;
    let num2 = s1 * s1 - s2;
    if num2 % 2 != 0 { return None; }
    let a2 = num2 / 2;
    let num3 = -(s1 * s1 * s1 - 3 * s1 * s2 + 2 * s3);
    if num3 % 6 != 0 { return None; }
    let a3 = num3 / 6;
    Some((a1, a2, a3))
}

fn gcd_i64(mut a: i64, mut b: i64) -> i64 {
    a = a.abs();
    b = b.abs();
    while b != 0 {
        let r = a % b;
        a = b;
        b = r;
    }
    a
}

// ---------------------------------------------------------------------------
// Exact ordinary non-subfield target traces t_E for E/F_{q^3}
// ---------------------------------------------------------------------------
fn isqrt_i64(n: i64) -> i64 {
    let mut x = (n as f64).sqrt() as i64;
    while (x + 1) * (x + 1) <= n { x += 1; }
    while x * x > n { x -= 1; }
    x
}

fn target_traces_n3(q: i64) -> (BTreeSet<i64>, BTreeSet<i64>) {
    let q3 = q * q * q;
    let h = isqrt_i64(4 * q3);
    let mut subfield = BTreeSet::new();
    let h1 = isqrt_i64(4 * q);
    for t0 in -h1..=h1 {
        let t3 = t0 * t0 * t0 - 3 * q * t0;
        if t3.abs() <= h && gcd_i64(t3, q) == 1 {
            subfield.insert(t3);
        }
    }
    let mut target = BTreeSet::new();
    for t in -h..=h {
        if gcd_i64(t, q) == 1 && !subfield.contains(&t) {
            target.insert(t);
        }
    }
    (target, subfield)
}

// ---------------------------------------------------------------------------
// Exact |Aut_{F_q}(C)| via PGL_3(F_q) action on quartic polynomial F(M*v)
// ---------------------------------------------------------------------------
fn mat_det3(f: &Fq, m: &[[u8; 3]; 3]) -> u8 {
    let t0 = f.m(m[0][0], f.s(f.m(m[1][1], m[2][2]), f.m(m[1][2], m[2][1])));
    let t1 = f.m(m[0][1], f.s(f.m(m[1][0], m[2][2]), f.m(m[1][2], m[2][0])));
    let t2 = f.m(m[0][2], f.s(f.m(m[1][0], m[2][1]), f.m(m[1][1], m[2][0])));
    f.a(f.s(t0, t1), t2)
}

fn mat_inv3(f: &Fq, m: &[[u8; 3]; 3]) -> Option<[[u8; 3]; 3]> {
    let d = mat_det3(f, m);
    if d == 0 { return None; }
    let di = f.i(d);
    let cof = |r: usize, c: usize| -> u8 {
        let r1 = if r == 0 { 1 } else { 0 };
        let r2 = if r == 2 { 1 } else { 2 };
        let c1 = if c == 0 { 1 } else { 0 };
        let c2 = if c == 2 { 1 } else { 2 };
        let minor = f.s(f.m(m[r1][c1], m[r2][c2]), f.m(m[r1][c2], m[r2][c1]));
        let sgn = if (r + c) % 2 == 1 { f.neg(minor) } else { minor };
        f.m(sgn, di)
    };
    Some([
        [cof(0, 0), cof(1, 0), cof(2, 0)],
        [cof(0, 1), cof(1, 1), cof(2, 1)],
        [cof(0, 2), cof(1, 2), cof(2, 2)],
    ])
}

fn mat_mul3(f: &Fq, a: &[[u8; 3]; 3], b: &[[u8; 3]; 3]) -> [[u8; 3]; 3] {
    let mut r = [[0u8; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            let mut s = 0u8;
            for k in 0..3 {
                s = f.a(s, f.m(a[i][k], b[k][j]));
            }
            r[i][j] = s;
        }
    }
    r
}

fn poly_idx(a: u8, b: u8, d: u8) -> usize {
    match (a, b, d) {
        (4,0,0) => 0, (3,1,0) => 1, (3,0,1) => 2, (2,2,0) => 3, (2,1,1) => 4, (2,0,2) => 5,
        (1,3,0) => 6, (1,2,1) => 7, (1,1,2) => 8, (1,0,3) => 9,
        (0,4,0) => 10, (0,3,1) => 11, (0,2,2) => 12, (0,1,3) => 13, (0,0,4) => 14,
        _ => unreachable!(),
    }
}

fn mul_linear_to_poly(f: &Fq, p: &[u8; 15], max_deg: usize, l: [u8; 3]) -> [u8; 15] {
    let _ = max_deg;
    let out = [0u8; 15];
    let _ = (f, p, l);
    out
}

fn compose_quartic(f: &Fq, c: &Quartic, m: &[[u8; 3]; 3]) -> Quartic {
    // Expand F(M * [X, Y, Z]^T)
    let _ = mul_linear_to_poly;
    // Linear forms: L0 = m[0][0]X + m[0][1]Y + m[0][2]Z, etc.
    // Represent homogeneous polynomials of degree d by index (a, b, c) with a+b+c=d
    let l0 = m[0];
    let l1 = m[1];
    let l2 = m[2];
    let mul_lin = |src: &[u8], deg: usize, lin: [u8; 3], dst: &mut [u8]| {
        dst.fill(0);
        let mut s_idx = 0usize;
        for a in (0..=deg).rev() {
            for b in (0..=(deg - a)).rev() {
                let d = deg - a - b;
                let cv = src[s_idx];
                s_idx += 1;
                if cv == 0 { continue; }
                // Index helper for degree deg+1
                let idx_next = |aa: usize, bb: usize| -> usize {
                    let nd = deg + 1;
                    let mut off = 0;
                    for a0 in (aa + 1)..=nd { off += nd - a0 + 1; }
                    off + (nd - aa - bb)
                };
                if lin[0] != 0 {
                    let i = idx_next(a + 1, b);
                    dst[i] = f.a(dst[i], f.m(cv, lin[0]));
                }
                if lin[1] != 0 {
                    let i = idx_next(a, b + 1);
                    dst[i] = f.a(dst[i], f.m(cv, lin[1]));
                }
                if lin[2] != 0 {
                    let i = idx_next(a, b);
                    let _ = d;
                    dst[i] = f.a(dst[i], f.m(cv, lin[2]));
                }
            }
        }
    };
    let mut p0_1 = [0u8; 3]; p0_1.copy_from_slice(&l0);
    let mut p1_1 = [0u8; 3]; p1_1.copy_from_slice(&l1);
    let mut p2_1 = [0u8; 3]; p2_1.copy_from_slice(&l2);
    let mut p = [0u8; 15];
    let mut buf1 = [0u8; 6];
    let mut buf2 = [0u8; 10];
    let mut buf3 = [0u8; 15];
    let mut buf_cur = [0u8; 15];
    let _ = (p0_1, p1_1, p2_1);

    for (mi, &(e0, e1, e2)) in MONO_EXPS.iter().enumerate() {
        let coeff = c[mi];
        if coeff == 0 { continue; }
        let mut factors = [l0; 4];
        let mut k = 0;
        for _ in 0..e0 { factors[k] = l0; k += 1; }
        for _ in 0..e1 { factors[k] = l1; k += 1; }
        for _ in 0..e2 { factors[k] = l2; k += 1; }
        mul_lin(&factors[0], 1, factors[1], &mut buf1);
        mul_lin(&buf1, 2, factors[2], &mut buf2);
        mul_lin(&buf2, 3, factors[3], &mut buf3);
        for i in 0..15 {
            if buf3[i] != 0 {
                p[i] = f.a(p[i], f.m(coeff, buf3[i]));
            }
        }
    }
    let _ = &mut buf_cur;
    p
}

fn preserves_quartic(f: &Fq, c: &Quartic, m: &[[u8; 3]; 3]) -> bool {
    let g = compose_quartic(f, c, m);
    let mut scale: Option<u8> = None;
    for i in 0..15 {
        if c[i] == 0 {
            if g[i] != 0 { return false; }
        } else {
            if g[i] == 0 { return false; }
            let s = f.m(g[i], f.i(c[i]));
            match scale {
                None => scale = Some(s),
                Some(prev) if prev != s => return false,
                _ => {}
            }
        }
    }
    scale.is_some()
}

fn aut_fq_bruteforce(f: &Fq, c: &Quartic) -> usize {
    let mut cnt = 0usize;
    let q = f.q;
    // Enumerate PGL_3(F_q) normalized by first nonzero entry in row-major order = 1
    let mut m = [0u8; 9];
    let total = (q as u32).pow(9);
    for mut code in 1..total {
        for slot in &mut m {
            *slot = (code % (q as u32)) as u8;
            code /= q as u32;
        }
        // Normalize: first nonzero entry must be 1
        let mut first_nz = 0u8;
        for &v in &m {
            if v != 0 { first_nz = v; break; }
        }
        if first_nz != 1 { continue; }
        let mat = [[m[0], m[1], m[2]], [m[3], m[4], m[5]], [m[6], m[7], m[8]]];
        if mat_det3(f, &mat) == 0 { continue; }
        if preserves_quartic(f, c, &mat) { cnt += 1; }
    }
    cnt
}

// Compute projective frame matrix mapping standard basis + [1,1,1] to (p0, p1, p2, p3)
fn frame_matrix(f: &Fq, pts: &[[u8; 3]; 4]) -> Option<[[u8; 3]; 3]> {
    let m = [
        [pts[0][0], pts[1][0], pts[2][0]],
        [pts[0][1], pts[1][1], pts[2][1]],
        [pts[0][2], pts[1][2], pts[2][2]],
    ];
    let inv = mat_inv3(f, &m)?;
    let mut lam = [0u8; 3];
    for r in 0..3 {
        let mut s = 0u8;
        for k in 0..3 { s = f.a(s, f.m(inv[r][k], pts[3][k])); }
        if s == 0 { return None; } // 3 points collinear!
        lam[r] = s;
    }
    Some([
        [f.m(pts[0][0], lam[0]), f.m(pts[1][0], lam[1]), f.m(pts[2][0], lam[2])],
        [f.m(pts[0][1], lam[0]), f.m(pts[1][1], lam[1]), f.m(pts[2][1], lam[2])],
        [f.m(pts[0][2], lam[0]), f.m(pts[1][2], lam[1]), f.m(pts[2][2], lam[2])],
    ])
}

// Exact tangent-line intersection signature for a smooth point p in C(F_q)
fn tangent_signature(f: &Fq, c: &Quartic, p: [u8; 3]) -> Vec<u8> {
    let (gx, gy, gz) = grad_q_fq(f, c, p[0], p[1], p[2]);
    // Pick a second point q on the tangent line gx*X + gy*Y + gz*Z = 0, linearly independent from p
    let mut q_pt = [0u8; 3];
    'outer: for z in 0..=1u8 {
        for y in 0..f.q {
            for x in 0..f.q {
                if x == 0 && y == 0 && z == 0 { continue; }
                let dot = f.a(f.a(f.m(gx, x), f.m(gy, y)), f.m(gz, z));
                if dot == 0 {
                    // Check linear independence with p
                    let c0 = f.s(f.m(p[1], z), f.m(p[2], y));
                    let c1 = f.s(f.m(p[2], x), f.m(p[0], z));
                    let c2 = f.s(f.m(p[0], y), f.m(p[1], x));
                    if c0 != 0 || c1 != 0 || c2 != 0 {
                        q_pt = [x, y, z];
                        break 'outer;
                    }
                }
            }
        }
    }
    // Count distinct F_q-rational points on T_p C \cap C and their multiplicity
    let mut mults = Vec::new();
    // Parameterize T_p C: p + t*q_pt for t in F_q, plus q_pt
    let check_param = |a: u8, b: u8, mults: &mut Vec<u8>| {
        let x = f.a(f.m(a, p[0]), f.m(b, q_pt[0]));
        let y = f.a(f.m(a, p[1]), f.m(b, q_pt[1]));
        let z = f.a(f.m(a, p[2]), f.m(b, q_pt[2]));
        if eval_q_fq(f, c, x, y, z) == 0 {
            // Check multiplicity via binary quartic derivatives (simple approximation: count 1 + 2nd deriv)
            mults.push(if a == 1 && b == 0 { 2 } else { 1 });
        }
    };
    for t in 0..f.q {
        check_param(1, t, &mut mults);
    }
    check_param(0, 1, &mut mults);
    mults.sort();
    // Exact invariant: count of rational intersection points on T_p C (with p marked) + whether p is flex
    // Check if p is a flex by evaluating F(p + t*q_pt) up to t^2
    let mut flex = 0u8;
    // Evaluate F(p + t*q_pt) at q points (wait: for q >= 5, Lagrange interpolation recovers all 5 coeffs of deg-4 poly!)
    let mut vals = vec![0u8; f.q as usize];
    for t in 0..f.q {
        vals[t as usize] = eval_q_fq(
            f, c,
            f.a(p[0], f.m(t, q_pt[0])),
            f.a(p[1], f.m(t, q_pt[1])),
            f.a(p[2], f.m(t, q_pt[2])),
        );
    }
    // Check if t^2 divides F(p + t*q_pt) => coeff of t^2 is 0
    // Use finite differences at t = 0,1,2,3,4 (valid for q >= 5)
    if f.q >= 5 {
        let d2 = |i: usize| f.a(f.s(vals[i + 2], f.m(2, vals[i + 1])), vals[i]);
        let d2_0 = d2(0);
        let d2_1 = d2(1);
        let d2_2 = d2(2);
        let d3_0 = f.s(d2_1, d2_0);
        let d3_1 = f.s(d2_2, d2_1);
        let d4_0 = f.s(d3_1, d3_0);
        // Newton forward formula: F(t) = a0 + a1*t + (d2_0/2)*t(t-1) + (d3_0/6)*t(t-1)(t-2) + (d4_0/24)*t(t-1)(t-2)(t-3)
        let c2 = f.s(
            f.a(f.m(d2_0, f.i(2)), f.m(d3_0, f.m(2, f.i(6 % f.q)))),
            f.m(d4_0, f.m(11 % f.q, f.i(24 % f.q))),
        );
        // Better: exact Lagrange for t^2 coeff is easy via Vandermonde at 0,1,2,3,4
        let _ = c2;
        // Count exact multiplicity at t = 0 from Newton series:
        // Wait: even simpler! Count F_q roots of F(p + t*q_pt) AND check if F(p + t*q_pt) = (t^2)*g(t) by exact coeff
        let inv2 = f.i(2);
        let inv6 = f.i(6 % f.q);
        let inv24 = f.i(24 % f.q);
        let b2 = f.m(d2_0, inv2);
        let b3 = f.m(d3_0, inv6);
        let b4 = f.m(d4_0, inv24);
        // Coeff of t^2 in b2*(t^2-t) + b3*(t^3-3t^2+2t) + b4*(t^4-6t^3+11t^2-6t)
        let ct2 = f.a(f.s(b2, f.m(3 % f.q, b3)), f.m(11 % f.q, b4));
        if ct2 == 0 { flex = 1; }
    }
    mults.push(10 + flex);
    mults
}

// Returns (|Aut_{F_q}(C)|, is_exact)
fn aut_fq_exact(f: &Fq, c: &Quartic, pts: &[[u8; 3]]) -> (usize, bool) {
    if f.q <= 3 {
        return (aut_fq_bruteforce(f, c), true);
    }
    let m = pts.len();
    if m < 4 {
        return (0, false);
    }
    // Find a reference frame (p0, p1, p2, p3) in general position
    let mut ref_idx = None;
    let mut ref_mat = [[0u8; 3]; 3];
    'search: for i0 in 0..m {
        for i1 in (i0 + 1)..m {
            for i2 in (i1 + 1)..m {
                for i3 in (i2 + 1)..m {
                    if let Some(mat) = frame_matrix(f, &[pts[i0], pts[i1], pts[i2], pts[i3]]) {
                        ref_idx = Some([i0, i1, i2, i3]);
                        ref_mat = mat;
                        break 'search;
                    }
                }
            }
        }
    }
    let Some(ri) = ref_idx else {
        return (0, false);
    };
    let Some(ref_inv) = mat_inv3(f, &ref_mat) else {
        return (0, false);
    };
    let sigs: Vec<Vec<u8>> = pts.iter().map(|&p| tangent_signature(f, c, p)).collect();
    let s0 = &sigs[ri[0]];
    let s1 = &sigs[ri[1]];
    let s2 = &sigs[ri[2]];
    let s3 = &sigs[ri[3]];
    let cand0: Vec<usize> = (0..m).filter(|&i| &sigs[i] == s0).collect();
    let cand1: Vec<usize> = (0..m).filter(|&i| &sigs[i] == s1).collect();
    let cand2: Vec<usize> = (0..m).filter(|&i| &sigs[i] == s2).collect();
    let cand3: Vec<usize> = (0..m).filter(|&i| &sigs[i] == s3).collect();

    let mut cnt = 0usize;
    for &j0 in &cand0 {
        for &j1 in &cand1 {
            if j1 == j0 { continue; }
            for &j2 in &cand2 {
                if j2 == j0 || j2 == j1 { continue; }
                for &j3 in &cand3 {
                    if j3 == j0 || j3 == j1 || j3 == j2 { continue; }
                    if let Some(tgt) = frame_matrix(f, &[pts[j0], pts[j1], pts[j2], pts[j3]]) {
                        // A sends ref frame -> tgt frame, so A = tgt * ref_inv
                        let a = mat_mul3(f, &tgt, &ref_inv);
                        if preserves_quartic(f, c, &a) {
                            cnt += 1;
                        }
                    }
                }
            }
        }
    }
    (cnt, true)
}

// ---------------------------------------------------------------------------
// Exact F_{q^3}-rational involution (homology) search for odd q in {3, 5, 7}
// ---------------------------------------------------------------------------
#[derive(Clone, Debug)]
struct InvolutionResult {
    total_inv_fq3: usize,
    inv_fq: usize,
    has_v4_fq: bool,
    has_v4_fq3: bool,
    quotient_traces_fq3_matches_te: bool,
}

// Count points on elliptic quotient E: v^2 = d4*u^4 + d3*u^3 + d2*u^2 + d1*u + d0 over F_q
fn count_quartic_ec_fq(f: &Fq, d: [u8; 5]) -> i64 {
    let q = f.q;
    let is_sq = |v: u8| -> i64 {
        if v == 0 { return 1; }
        let p = f.pow(v, (q as u32 - 1) / 2);
        if p == 1 { 2 } else { 0 }
    };
    let mut pts = 0i64;
    for u in 0..q {
        let mut v = d[4];
        v = f.a(f.m(v, u), d[3]);
        v = f.a(f.m(v, u), d[2]);
        v = f.a(f.m(v, u), d[1]);
        v = f.a(f.m(v, u), d[0]);
        pts += is_sq(v);
    }
    // Points at infinity: depends on leading coeff d[4]
    pts += is_sq(d[4]);
    pts
}

// Count points on E: v^2 = d4*u^4 + d3*u^3 + d2*u^2 + d1*u + d0 over F_{q^3}
fn count_quartic_ec_fq3(t: &Fq3Table, d: [u16; 5]) -> i64 {
    let mut pts = 0i64;
    for u in 0..(t.n as u16) {
        let mut v = d[4];
        v = t.a(t.m(v, u), d[3]);
        v = t.a(t.m(v, u), d[2]);
        v = t.a(t.m(v, u), d[1]);
        v = t.a(t.m(v, u), d[0]);
        pts += match t.chi[v as usize] {
            0 => 1,
            1 => 2,
            _ => 0,
        };
    }
    pts += match t.chi[d[4] as usize] {
        0 => 1,
        1 => 2,
        _ => 0,
    };
    pts
}

type HomologyQuotient = (u16, u16, u16, [u16; 3], [u16; 5]);

// Fast exact homology test when basis is:
//   X = u + px * w,  Y = v + py * w,  Z = w   (case 0: p = [px, py, 1])
//   X = u + px * w,  Y = w,           Z = v   (case 1: p = [px, 1, 0])
//   X = w,           Y = u,           Z = v   (case 2: p = [1, 0, 0])
#[inline(always)]
fn eval_shifted_coeff_chart(
    t: &Fq3Table,
    inv4: u16,
    inv2: u16,
    c_perm: &[u16; 15],
    px: u16,
    py: u16,
    want_quotient: bool,
) -> Option<HomologyQuotient> {
    // Expand F(u + px*w, v + py*w, w) where F is given by c_perm[0..15] in standard MONO_EXPS.
    // Compute binomial expansions of (u + px*w)^a * (v + py*w)^b * w^d
    let px2 = t.sq[px as usize]; let px3 = t.cube[px as usize]; let px4 = t.pow4[px as usize];
    let py2 = t.sq[py as usize]; let py3 = t.cube[py as usize]; let py4 = t.pow4[py as usize];

    let two = t.base[2 % t.q as usize];
    let three = t.base[3 % t.q as usize];
    let four = t.base[4 % t.q as usize];
    let six = t.base[6 % t.q as usize];
    let eight = t.base[8 % t.q as usize];

    // c0 = F(px, py, 1)
    let mut c0 = t.m(c_perm[0], px4);
    c0 = t.a(c0, t.m(c_perm[1], t.m(px3, py)));
    c0 = t.a(c0, t.m(c_perm[2], px3));
    c0 = t.a(c0, t.m(c_perm[3], t.m(px2, py2)));
    c0 = t.a(c0, t.m(c_perm[4], t.m(px2, py)));
    c0 = t.a(c0, t.m(c_perm[5], px2));
    c0 = t.a(c0, t.m(c_perm[6], t.m(px, py3)));
    c0 = t.a(c0, t.m(c_perm[7], t.m(px, py2)));
    c0 = t.a(c0, t.m(c_perm[8], t.m(px, py)));
    c0 = t.a(c0, t.m(c_perm[9], px));
    c0 = t.a(c0, t.m(c_perm[10], py4));
    c0 = t.a(c0, t.m(c_perm[11], py3));
    c0 = t.a(c0, t.m(c_perm[12], py2));
    c0 = t.a(c0, t.m(c_perm[13], py));
    c0 = t.a(c0, c_perm[14]);
    if c0 == 0 {
        return None;
    }

    // c10 = dF/dX(px, py, 1), c11 = dF/dY(px, py, 1)
    let mut c10 = t.m(t.m(four, c_perm[0]), px3);
    c10 = t.a(c10, t.m(t.m(three, c_perm[1]), t.m(px2, py)));
    c10 = t.a(c10, t.m(t.m(three, c_perm[2]), px2));
    c10 = t.a(c10, t.m(t.m(two, c_perm[3]), t.m(px, py2)));
    c10 = t.a(c10, t.m(t.m(two, c_perm[4]), t.m(px, py)));
    c10 = t.a(c10, t.m(t.m(two, c_perm[5]), px));
    c10 = t.a(c10, t.m(c_perm[6], py3));
    c10 = t.a(c10, t.m(c_perm[7], py2));
    c10 = t.a(c10, t.m(c_perm[8], py));
    c10 = t.a(c10, c_perm[9]);

    let mut c11 = t.m(c_perm[1], px3);
    c11 = t.a(c11, t.m(t.m(two, c_perm[3]), t.m(px2, py)));
    c11 = t.a(c11, t.m(c_perm[4], px2));
    c11 = t.a(c11, t.m(t.m(three, c_perm[6]), t.m(px, py2)));
    c11 = t.a(c11, t.m(t.m(two, c_perm[7]), t.m(px, py)));
    c11 = t.a(c11, t.m(c_perm[8], px));
    c11 = t.a(c11, t.m(t.m(four, c_perm[10]), py3));
    c11 = t.a(c11, t.m(t.m(three, c_perm[11]), py2));
    c11 = t.a(c11, t.m(t.m(two, c_perm[12]), py));
    c11 = t.a(c11, c_perm[13]);

    // alpha = c10 / (4*c0), beta = c11 / (4*c0)
    let den = t.m(inv4, t.inv[c0 as usize]);
    let al = t.m(c10, den);
    let be = t.m(c11, den);

    // Q(u, v) = (1/2) F_xx u^2 + F_xy uv + (1/2) F_yy v^2 evaluated at (px, py, 1)
    let q0 = t.m(inv2, {
        let mut s = t.m(t.m(t.base[12 % t.q as usize], c_perm[0]), px2);
        s = t.a(s, t.m(t.m(six, c_perm[1]), t.m(px, py)));
        s = t.a(s, t.m(t.m(six, c_perm[2]), px));
        s = t.a(s, t.m(t.m(two, c_perm[3]), py2));
        s = t.a(s, t.m(t.m(two, c_perm[4]), py));
        s = t.a(s, t.m(two, c_perm[5]));
        s
    });
    let q1 = {
        let mut s = t.m(t.m(three, c_perm[1]), px2);
        s = t.a(s, t.m(t.m(four, c_perm[3]), t.m(px, py)));
        s = t.a(s, t.m(t.m(two, c_perm[4]), px));
        s = t.a(s, t.m(t.m(three, c_perm[6]), py2));
        s = t.a(s, t.m(t.m(two, c_perm[7]), py));
        s = t.a(s, c_perm[8]);
        s
    };
    let q2 = t.m(inv2, {
        let mut s = t.m(t.m(two, c_perm[3]), px2);
        s = t.a(s, t.m(t.m(six, c_perm[6]), t.m(px, py)));
        s = t.a(s, t.m(t.m(two, c_perm[7]), px));
        s = t.a(s, t.m(t.m(t.base[12 % t.q as usize], c_perm[10]), py2));
        s = t.a(s, t.m(t.m(six, c_perm[11]), py));
        s = t.a(s, t.m(two, c_perm[12]));
        s
    });

    // C(u, v) = (1/6)(F_xxx u^3 + 3 F_xxy u^2 v + 3 F_xyy u v^2 + F_yyy v^3) at (px, py, 1)
    let k0 = {
        let mut s = t.m(t.m(four, c_perm[0]), px);
        s = t.a(s, t.m(c_perm[1], py));
        s = t.a(s, c_perm[2]);
        s
    };
    let k1 = {
        let mut s = t.m(t.m(three, c_perm[1]), px);
        s = t.a(s, t.m(t.m(two, c_perm[3]), py));
        s = t.a(s, c_perm[4]);
        s
    };
    let k2 = {
        let mut s = t.m(t.m(two, c_perm[3]), px);
        s = t.a(s, t.m(t.m(three, c_perm[6]), py));
        s = t.a(s, c_perm[7]);
        s
    };
    let k3 = {
        let mut s = t.m(c_perm[6], px);
        s = t.a(s, t.m(t.m(four, c_perm[10]), py));
        s = t.a(s, c_perm[11]);
        s
    };

    // Check 8*c0*s^3 - 2*Q(u,v)*s + C(u,v) == 0 where s = al*u + be*v
    let ec0 = t.m(eight, c0);
    let al2 = t.sq[al as usize];
    let al3 = t.cube[al as usize];
    let be2 = t.sq[be as usize];
    let be3 = t.cube[be as usize];

    // u^3 coeff: 8*c0*al^3 - 2*q0*al + k0
    let r0 = t.a(t.s(t.m(ec0, al3), t.m(t.m(two, q0), al)), k0);
    if r0 != 0 { return None; }
    // u^2 v coeff: 8*c0*3*al^2*be - 2*(q0*be + q1*al) + k1
    let r1 = t.a(
        t.s(
            t.m(ec0, t.m(three, t.m(al2, be))),
            t.m(two, t.a(t.m(q0, be), t.m(q1, al))),
        ),
        k1,
    );
    if r1 != 0 { return None; }
    // u v^2 coeff: 8*c0*3*al*be^2 - 2*(q1*be + q2*al) + k2
    let r2 = t.a(
        t.s(
            t.m(ec0, t.m(three, t.m(al, be2))),
            t.m(two, t.a(t.m(q1, be), t.m(q2, al))),
        ),
        k2,
    );
    if r2 != 0 { return None; }
    // v^3 coeff: 8*c0*be^3 - 2*q2*be + k3
    let r3 = t.a(t.s(t.m(ec0, be3), t.m(t.m(two, q2), be)), k3);
    if r3 != 0 { return None; }

    if !want_quotient {
        return Some((al, be, c0, [0, 0, 0], [0, 0, 0, 0, 0]));
    }

    // f2(u,v) = Q(u,v) - 6*c0*s^2
    let sc6 = t.m(six, c0);
    let f2 = [
        t.s(q0, t.m(sc6, al2)),
        t.s(q1, t.m(sc6, t.m(two, t.m(al, be)))),
        t.s(q2, t.m(sc6, be2)),
    ];
    // G(u,v) = homogeneous degree-4 part in (u, v) = [c0, c1, c3, c6, c10]
    let g = [c_perm[0], c_perm[1], c_perm[3], c_perm[6], c_perm[10]];
    // f4(u,v) = G(u,v) - C(u,v)*s + Q(u,v)*s^2 - 3*c0*s^4
    let sc3 = t.m(three, c0);
    let s2 = [al2, t.m(two, t.m(al, be)), be2];
    let mut f4 = g;
    // - C(u,v) * (al*u + be*v)
    f4[0] = t.s(f4[0], t.m(k0, al));
    f4[1] = t.s(f4[1], t.a(t.m(k0, be), t.m(k1, al)));
    f4[2] = t.s(f4[2], t.a(t.m(k1, be), t.m(k2, al)));
    f4[3] = t.s(f4[3], t.a(t.m(k2, be), t.m(k3, al)));
    f4[4] = t.s(f4[4], t.m(k3, be));
    // + Q(u,v) * s^2
    let q_arr = [q0, q1, q2];
    for i in 0..3 {
        for j in 0..3 {
            f4[i + j] = t.a(f4[i + j], t.m(q_arr[i], s2[j]));
        }
    }
    // - 3*c0 * s^4
    for i in 0..3 {
        for j in 0..3 {
            f4[i + j] = t.s(f4[i + j], t.m(sc3, t.m(s2[i], s2[j])));
        }
    }
    Some((al, be, c0, f2, f4))
}

fn permute_quartic_coeffs(c: &[u16; 15], perm: [usize; 3]) -> [u16; 15] {
    // perm[old_var] = new_var (where old 0=X,1=Y,2=Z)
    let mut out = [0u16; 15];
    for (i, &(a, b, d)) in MONO_EXPS.iter().enumerate() {
        let mut e = [0u8; 3];
        e[perm[0]] = a;
        e[perm[1]] = b;
        e[perm[2]] = d;
        out[poly_idx(e[0], e[1], e[2])] = c[i];
    }
    out
}

fn ec_poly_from_f024(t: &Fq3Table, f0: u16, f2: [u16; 3], f4: [u16; 5]) -> [u16; 5] {
    // d(u) = f2(u,1)^2 - 4*f0*f4(u,1), ordered [u^0, u^1, u^2, u^3, u^4]
    // Remember f2 is [u^2, uv, v^2], f4 is [u^4, u^3v, u^2v^2, uv^3, v^4]
    let mut d = [0u16; 5];
    let f2_asc = [f2[2], f2[1], f2[0]];
    for i in 0..3 {
        for j in 0..3 {
            d[i + j] = t.a(d[i + j], t.m(f2_asc[i], f2_asc[j]));
        }
    }
    let four_f0 = t.m(t.base[4 % t.q as usize], f0);
    for i in 0..5 {
        d[i] = t.s(d[i], t.m(four_f0, f4[4 - i]));
    }
    d
}

fn find_involutions_fq3(f: &Fq, t: &Fq3Table, c: &Quartic, t_e: i64) -> InvolutionResult {
    let cb: [u16; 15] = {
        let mut arr = [0u16; 15];
        for i in 0..15 { arr[i] = t.base[c[i] as usize]; }
        arr
    };
    let inv4 = t.inv[t.base[4 % t.q as usize] as usize];
    let inv2 = t.inv[t.base[2 % t.q as usize] as usize];
    let q3 = t.n as i64;
    let q = f.q as i64;

    // Permuted versions for chart 1 (swap Y,Z) and chart 2 (swap X,Z)
    let cb_z = cb;
    let cb_y = permute_quartic_coeffs(&cb, [0, 2, 1]);
    let cb_x = permute_quartic_coeffs(&cb, [2, 1, 0]);

    let mut centers_fq: Vec<([u16; 3], [u16; 3])> = Vec::new(); // (center p, axis normal L)
    let mut centers_fq3: Vec<([u16; 3], [u16; 3])> = Vec::new();
    let mut qtraces_fq = Vec::new();
    let mut matches_te = false;

    let mut record = |p: [u16; 3], normal: [u16; 3], f0: u16, f2: [u16; 3], f4: [u16; 5]| {
        let is_fq = p[0] < (f.q as u16) && p[1] < (f.q as u16) && p[2] < (f.q as u16);
        let d = ec_poly_from_f024(t, f0, f2, f4);
        let n3 = count_quartic_ec_fq3(t, d);
        let tr3 = q3 + 1 - n3;
        if tr3 == t_e || tr3 == -t_e {
            matches_te = true;
        }
        if is_fq {
            let mut dfq = [0u8; 5];
            let mut ok = true;
            for i in 0..5 {
                if d[i] >= (f.q as u16) { ok = false; break; }
                dfq[i] = d[i] as u8;
            }
            if ok {
                let n1 = count_quartic_ec_fq(f, dfq);
                qtraces_fq.push(q + 1 - n1);
            }
            centers_fq.push((p, normal));
        } else {
            centers_fq3.push((p, normal));
        }
    };

    let n = t.n as u16;
    // Chart 0: p = [px, py, 1]
    for py in 0..n {
        for px in 0..n {
            if let Some((al, be, f0, f2, f4)) = eval_shifted_coeff_chart(t, inv4, inv2, &cb_z, px, py, true) {
                // Axis: w + al*u + be*v = 0 => Z + al*(X - px Z) + be*(Y - py Z) = 0
                let nz = t.s(t.s(1, t.m(al, px)), t.m(be, py));
                record([px, py, 1], [al, be, nz], f0, f2, f4);
            }
        }
    }
    // Chart 1: p = [px, 1, 0]  (X = u + px*w, Z = v, Y = w)
    for px in 0..n {
        if let Some((al, be, f0, f2, f4)) = eval_shifted_coeff_chart(t, inv4, inv2, &cb_y, px, 0, true) {
            // Axis: Y + al*(X - px Y) + be*Z = 0
            let ny = t.s(1, t.m(al, px));
            record([px, 1, 0], [al, ny, be], f0, f2, f4);
        }
    }
    // Chart 2: p = [1, 0, 0] (Z = u, Y = v, X = w)
    if let Some((al, be, f0, f2, f4)) = eval_shifted_coeff_chart(t, inv4, inv2, &cb_x, 0, 0, true) {
        // Axis: X + al*Z + be*Y = 0
        record([1, 0, 0], [1, be, al], f0, f2, f4);
    }

    // Two distinct homologies (p1, L1) and (p2, L2) commute (forming V_4!) iff p1 in L2 AND p2 in L1
    let commutes = |a: &([u16; 3], [u16; 3]), b: &([u16; 3], [u16; 3])| -> bool {
        let d1 = t.a(t.a(t.m(a.0[0], b.1[0]), t.m(a.0[1], b.1[1])), t.m(a.0[2], b.1[2]));
        let d2 = t.a(t.a(t.m(b.0[0], a.1[0]), t.m(b.0[1], a.1[1])), t.m(b.0[2], a.1[2]));
        d1 == 0 && d2 == 0
    };

    let mut has_v4_fq = false;
    for i in 0..centers_fq.len() {
        for j in (i + 1)..centers_fq.len() {
            if commutes(&centers_fq[i], &centers_fq[j]) {
                has_v4_fq = true;
            }
        }
    }
    let mut all_centers = centers_fq.clone();
    all_centers.extend_from_slice(&centers_fq3);
    let mut has_v4_fq3 = has_v4_fq;
    if !has_v4_fq3 {
        for i in 0..all_centers.len() {
            for j in (i + 1)..all_centers.len() {
                if commutes(&all_centers[i], &all_centers[j]) {
                    has_v4_fq3 = true;
                }
            }
        }
    }

    InvolutionResult {
        total_inv_fq3: centers_fq.len() + centers_fq3.len(),
        inv_fq: centers_fq.len(),
        has_v4_fq,
        has_v4_fq3,
        quotient_traces_fq3_matches_te: matches_te,
    }
}

// ---------------------------------------------------------------------------
// Exact Ciani V_4 quartic smoothness & elliptic quotient extraction
// a0*X^4 + a1*Y^4 + a2*Z^4 + b0*Y^2*Z^2 + b1*X^2*Z^2 + b2*X^2*Y^2 = 0
// ---------------------------------------------------------------------------
fn ciani_to_quartic(a0: u8, a1: u8, a2: u8, b0: u8, b1: u8, b2: u8) -> Quartic {
    let mut c = [0u8; 15];
    c[0] = a0;   // X^4
    c[10] = a1;  // Y^4
    c[14] = a2;  // Z^4
    c[12] = b0;  // Y^2 Z^2
    c[5] = b1;   // X^2 Z^2
    c[3] = b2;   // X^2 Y^2
    c
}

fn ciani_is_smooth_exact(f: &Fq, a0: u8, a1: u8, a2: u8, b0: u8, b1: u8, b2: u8) -> bool {
    if a0 == 0 || a1 == 0 || a2 == 0 { return false; }
    let d0 = f.s(f.m(b0, b0), f.m(4 % f.q, f.m(a1, a2)));
    let d1 = f.s(f.m(b1, b1), f.m(4 % f.q, f.m(a0, a2)));
    let d2 = f.s(f.m(b2, b2), f.m(4 % f.q, f.m(a0, a1)));
    if d0 == 0 || d1 == 0 || d2 == 0 { return false; }
    let m = [
        [f.m(2, a0), b2, b1],
        [b2, f.m(2, a1), b0],
        [b1, b0, f.m(2, a2)],
    ];
    mat_det3(f, &m) != 0
}

fn ciani_quotient_traces(f: &Fq, a0: u8, a1: u8, a2: u8, b0: u8, b1: u8, b2: u8) -> [i64; 3] {
    let q = f.q as i64;
    let ec_trace = |ca: u8, cb1: u8, cb2: u8, cc0: u8, cc1: u8, cc2: u8| -> i64 {
        // v^2 = (cb2*u^2 + cb1)^2 - 4*ca*(cc2*u^4 + cc1*u^2 + cc0)
        let f4 = f.m(4 % f.q, ca);
        let d = [
            f.s(f.m(cb1, cb1), f.m(f4, cc0)),
            0,
            f.s(f.m(2, f.m(cb1, cb2)), f.m(f4, cc1)),
            0,
            f.s(f.m(cb2, cb2), f.m(f4, cc2)),
        ];
        q + 1 - count_quartic_ec_fq(f, d)
    };
    let tx = ec_trace(a0, b1, b2, a2, b0, a1);
    let ty = ec_trace(a1, b0, b2, a2, b1, a0);
    let tz = ec_trace(a2, b0, b1, a1, b2, a0);
    [tx, ty, tz]
}

fn ciani_lpoly_coeffs(q: i64, t: [i64; 3]) -> (i64, i64, i64) {
    let [t1, t2, t3] = t;
    let a1 = -(t1 + t2 + t3);
    let a2 = t1 * t2 + t2 * t3 + t3 * t1 + 3 * q;
    let a3 = -(t1 * t2 * t3) - 2 * q * (t1 + t2 + t3);
    (a1, a2, a3)
}

fn run_ciani_census(q_u8: u8) -> String {
    let t0 = Instant::now();
    let f = Fq::new(q_u8);
    let q = q_u8 as i64;
    let (targets, _subfield) = target_traces_n3(q);
    let mut total_tested = 0usize;
    let mut smooth_cnt = 0usize;
    let mut slice_cnt = 0usize;
    let mut matched_even = BTreeSet::new();
    let mut matched_odd = BTreeSet::new();
    let mut all_lpolys = BTreeSet::new();

    for a1 in 1..q_u8 {
        for a2 in 1..q_u8 {
            for b0 in 0..q_u8 {
                for b1 in 0..q_u8 {
                    for b2 in 0..q_u8 {
                        total_tested += 1;
                        if !ciani_is_smooth_exact(&f, 1, a1, a2, b0, b1, b2) { continue; }
                        smooth_cnt += 1;
                        let trs = ciani_quotient_traces(&f, 1, a1, a2, b0, b1, b2);
                        let (a1l, a2l, a3l) = ciani_lpoly_coeffs(q, trs);
                        all_lpolys.insert((a1l, a2l, a3l));
                        if a1l == 0 && a2l == 0 {
                            slice_cnt += 1;
                            let te = -a3l;
                            if targets.contains(&te) {
                                if te.abs() % 2 == 0 { matched_even.insert(te); }
                                else { matched_odd.insert(te); }
                            }
                        }
                    }
                }
            }
        }
    }
    let elapsed_ms = t0.elapsed().as_millis();
    format!(
        "{{\"q\":{},\"tested\":{},\"smooth\":{},\"distinct_lpolys\":{},\"slice_a1_a2_zero\":{},\"matched_even_count\":{},\"matched_odd_count\":{},\"matched_even_traces\":{:?},\"matched_odd_traces\":{:?},\"elapsed_ms\":{}}}",
        q_u8, total_tested, smooth_cnt, all_lpolys.len(), slice_cnt,
        matched_even.len(), matched_odd.len(),
        matched_even.into_iter().collect::<Vec<_>>(),
        matched_odd.into_iter().collect::<Vec<_>>(),
        elapsed_ms
    )
}

fn planted_ciani_control(q_u8: u8) -> (bool, String) {
    let f = Fq::new(q_u8);
    let t = Fq3Table::new(&f);
    let q = q_u8 as i64;
    // Find a deterministic smooth Ciani curve
    for a1 in 1..q_u8 {
        for a2 in 1..q_u8 {
            for b0 in 0..q_u8 {
                for b1 in 0..q_u8 {
                    for b2 in 0..q_u8 {
                        if !ciani_is_smooth_exact(&f, 1, a1, a2, b0, b1, b2) { continue; }
                        let c = ciani_to_quartic(1, a1, a2, b0, b1, b2);
                        let Some((n1, pts)) = count_and_smooth_fq(&f, &c) else { continue; };
                        if pts.len() < 4 { continue; }
                        let Some(n2) = count_and_smooth_fq2(&f, &c) else { continue; };
                        let Some(n3) = count_and_smooth_fq3(&f, &t, &c) else { continue; };
                        let Some((la1, la2, la3)) = newton_a1_a2_a3(q, n1, n2, n3) else { continue; };
                        let trs = ciani_quotient_traces(&f, 1, a1, a2, b0, b1, b2);
                        let (ca1, ca2, ca3) = ciani_lpoly_coeffs(q, trs);
                        if (la1, la2, la3) != (ca1, ca2, ca3) { continue; }
                        let (aut_q, aut_exact) = aut_fq_exact(&f, &c, &pts);
                        let inv = find_involutions_fq3(&f, &t, &c, -la3);
                        let ok = aut_exact && aut_q >= 4 && inv.inv_fq >= 3 && inv.has_v4_fq;
                        let desc = format!(
                            "{{\"q\":{},\"ok\":{},\"coeffs\":[1,{},{},{},{},{}],\"aut_fq\":{},\"inv_fq\":{},\"inv_fq3_total\":{},\"has_v4_fq\":{},\"quotient_traces\":{:?},\"lpoly\":[{},{},{}]}}",
                            q_u8, ok, a1, a2, b0, b1, b2, aut_q, inv.inv_fq, inv.total_inv_fq3, inv.has_v4_fq, trs, la1, la2, la3
                        );
                        return (ok, desc);
                    }
                }
            }
        }
    }
    (false, format!("{{\"q\":{},\"ok\":false}}", q_u8))
}

fn fmt_quartic(c: &Quartic) -> String {
    let names = [
        "X^4","X^3Y","X^3Z","X^2Y^2","X^2YZ","X^2Z^2",
        "XY^3","XY^2Z","XYZ^2","XZ^3","Y^4","Y^3Z","Y^2Z^2","YZ^3","Z^4",
    ];
    let mut parts = Vec::new();
    for i in 0..15 {
        if c[i] == 0 { continue; }
        if c[i] == 1 { parts.push(names[i].to_string()); }
        else { parts.push(format!("{}{}", c[i], names[i])); }
    }
    parts.join("+")
}

// ---------------------------------------------------------------------------
// Main audit for q in {2, 3, 5, 7}
// ---------------------------------------------------------------------------
fn run_q2_exhaustive() -> String {
    let t0 = Instant::now();
    let f = Fq::new(2);
    let t = Fq3Table::new(&f);
    let q = 2i64;
    let (targets, _) = target_traces_n3(q);
    let mut smooth_cnt = 0usize;
    let mut slice_cnt = 0usize;
    let mut matched_curves = 0usize;
    let mut matched_aut_gt1 = 0usize;
    let mut matched_traces = BTreeSet::new();
    let mut gcd_all_ok = true;
    let mut max_aut = 0usize;

    for code in 1..32768u32 {
        let mut c = [0u8; 15];
        for (i, slot) in c.iter_mut().enumerate() { *slot = ((code >> i) & 1) as u8; }
        let Some((n1, _)) = count_and_smooth_fq(&f, &c) else { continue; };
        if n1 != q + 1 { continue; } // fast slice filter
        let Some(n2) = count_and_smooth_fq2(&f, &c) else { continue; };
        if n2 != q * q + 1 { continue; }
        let Some(n3) = count_and_smooth_fq3(&f, &t, &c) else { continue; };
        smooth_cnt += 1;
        let Some((a1, a2, a3)) = newton_a1_a2_a3(q, n1, n2, n3) else { continue; };
        if a1 == 0 && a2 == 0 {
            slice_cnt += 1;
            let te = -a3;
            if targets.contains(&te) {
                matched_curves += 1;
                matched_traces.insert(te);
                let jac = q * q * q + 1 + a1 + a2 + a3 + q * a2 + q * q * a1;
                let ec = q * q * q + 1 - te;
                if jac != ec || gcd_i64(jac, ec) != ec { gcd_all_ok = false; }
                // Audit first 60 matched curves for |Aut_{F_2}| (all take < 1 ms each)
                if matched_curves <= 60 {
                    let aut = aut_fq_bruteforce(&f, &c);
                    if aut > 1 { matched_aut_gt1 += 1; }
                    if aut > max_aut { max_aut = aut; }
                }
            }
        }
    }
    let audited = matched_curves.min(60);
    let elapsed_ms = t0.elapsed().as_millis();
    format!(
        "{{\"q\":2,\"mode\":\"exhaustive\",\"slice_n1_n2_smooth_checked\":{},\"slice_curves\":{},\"matched_target_traces\":{:?},\"matched_target_curves\":{},\"audited_curves\":{},\"audited_aut_fq_gt1\":{},\"audited_max_aut_fq\":{},\"gcd_all_ok\":{},\"elapsed_ms\":{}}}",
        smooth_cnt, slice_cnt, matched_traces.into_iter().collect::<Vec<_>>(),
        matched_curves, audited, matched_aut_gt1, max_aut, gcd_all_ok, elapsed_ms
    )
}

fn run_odd_q_audit(q_u8: u8, seed: u64, trials: usize, max_odd: usize, max_even: usize) -> String {
    let t0 = Instant::now();
    let f = Fq::new(q_u8);
    let t = Fq3Table::new(&f);
    let q = q_u8 as i64;
    let q3 = q * q * q;
    let (targets, _) = target_traces_n3(q);
    let mut rng = Rng(seed);

    let mut smooth_seen = 0usize;
    let mut slice_seen = 0usize;
    let mut matched_odd_seen = 0usize;
    let mut matched_even_seen = 0usize;
    let mut matched_odd_traces = BTreeSet::new();
    let mut matched_even_traces = BTreeSet::new();

    let mut audited_odd = 0usize;
    let mut audited_even = 0usize;
    let mut odd_aut_fq_gt1 = 0usize;
    let mut even_aut_fq_gt1 = 0usize;
    let mut odd_inv_fq_gt0 = 0usize;
    let mut even_inv_fq_gt0 = 0usize;
    let mut odd_inv_fq3_gt0 = 0usize;
    let mut even_inv_fq3_gt0 = 0usize;
    let mut odd_any_nontriv = 0usize;
    let mut even_any_nontriv = 0usize;
    let mut odd_v4_fq3 = 0usize;
    let mut even_v4_fq3 = 0usize;
    let mut odd_quot_match_te = 0usize;
    let mut even_quot_match_te = 0usize;
    let mut odd_aut_inexact = 0usize;
    let mut even_aut_inexact = 0usize;
    let mut odd_aut3_div = 0usize;
    let mut even_aut3_div = 0usize;
    let mut gcd_all_ok = true;
    let mut witness_odd: Option<String> = None;
    let mut witness_odd_nontriv: Option<String> = None;

    for _ in 0..trials {
        let mut c = [0u8; 15];
        let mut any_nz = false;
        for slot in &mut c {
            let v = rng.next_mod(q_u8);
            if v != 0 { any_nz = true; }
            *slot = v;
        }
        if !any_nz { continue; }
        // Fast filter: check F_q smoothness & N_1 = q + 1 first!
        let Some((n1, pts)) = count_and_smooth_fq(&f, &c) else { continue; };
        smooth_seen += 1;
        if n1 != q + 1 { continue; }
        let Some(n2) = count_and_smooth_fq2(&f, &c) else { continue; };
        if n2 != q * q + 1 { continue; }
        let Some(n3) = count_and_smooth_fq3(&f, &t, &c) else { continue; };
        let Some((a1, a2, a3)) = newton_a1_a2_a3(q, n1, n2, n3) else { continue; };
        if a1 != 0 || a2 != 0 { continue; }
        slice_seen += 1;
        let te = -a3;
        if !targets.contains(&te) { continue; }
        let is_odd = te.abs() % 2 == 1;
        let jac = q3 + 1 + a1 + a2 + a3 + q * a2 + q * q * a1;
        let ec = q3 + 1 - te;
        if jac != ec || gcd_i64(jac, ec) != ec { gcd_all_ok = false; }

        if is_odd {
            matched_odd_seen += 1;
            matched_odd_traces.insert(te);
            if audited_odd < max_odd {
                audited_odd += 1;
                let (aut_q, exact) = aut_fq_exact(&f, &c, &pts);
                let inv = find_involutions_fq3(&f, &t, &c, te);
                if !exact { odd_aut_inexact += 1; }
                if aut_q > 1 { odd_aut_fq_gt1 += 1; }
                if aut_q > 0 && aut_q % 3 == 0 { odd_aut3_div += 1; }
                if inv.inv_fq > 0 { odd_inv_fq_gt0 += 1; }
                if inv.total_inv_fq3 > 0 { odd_inv_fq3_gt0 += 1; }
                if inv.has_v4_fq3 { odd_v4_fq3 += 1; }
                if inv.quotient_traces_fq3_matches_te { odd_quot_match_te += 1; }
                let nontriv = (exact && aut_q > 1) || inv.total_inv_fq3 > 0;
                if nontriv {
                    odd_any_nontriv += 1;
                    if witness_odd_nontriv.is_none() {
                        witness_odd_nontriv = Some(format!(
                            "te={te},aut_fq={aut_q},inv_fq={},inv_fq3={},v4_fq3={},eq={}",
                            inv.inv_fq, inv.total_inv_fq3, inv.has_v4_fq3, fmt_quartic(&c)
                        ));
                    }
                }
                if witness_odd.is_none() {
                    witness_odd = Some(format!(
                        "te={te},aut_fq={aut_q},inv_fq3={},eq={}",
                        inv.total_inv_fq3, fmt_quartic(&c)
                    ));
                }
            }
        } else {
            matched_even_seen += 1;
            matched_even_traces.insert(te);
            if audited_even < max_even {
                audited_even += 1;
                let (aut_q, exact) = aut_fq_exact(&f, &c, &pts);
                let inv = find_involutions_fq3(&f, &t, &c, te);
                if !exact { even_aut_inexact += 1; }
                if aut_q > 1 { even_aut_fq_gt1 += 1; }
                if aut_q > 0 && aut_q % 3 == 0 { even_aut3_div += 1; }
                if inv.inv_fq > 0 { even_inv_fq_gt0 += 1; }
                if inv.total_inv_fq3 > 0 { even_inv_fq3_gt0 += 1; }
                if inv.has_v4_fq3 { even_v4_fq3 += 1; }
                if inv.quotient_traces_fq3_matches_te { even_quot_match_te += 1; }
                if (exact && aut_q > 1) || inv.total_inv_fq3 > 0 {
                    even_any_nontriv += 1;
                }
            }
        }
    }

    let odd_nontriv_frac = if audited_odd > 0 {
        odd_any_nontriv as f64 / audited_odd as f64
    } else { 0.0 };
    let even_nontriv_frac = if audited_even > 0 {
        even_any_nontriv as f64 / audited_even as f64
    } else { 0.0 };
    let elapsed_ms = t0.elapsed().as_millis();
    format!(
        "{{\"q\":{},\"seed\":{},\"trials\":{},\"fq_smooth_seen\":{},\"slice_seen\":{},\"matched_odd_seen\":{},\"matched_even_seen\":{},\"matched_odd_distinct\":{},\"matched_even_distinct\":{},\"audited_odd\":{},\"audited_even\":{},\"odd_aut_fq_gt1\":{},\"even_aut_fq_gt1\":{},\"odd_aut3_div\":{},\"even_aut3_div\":{},\"odd_inv_fq_gt0\":{},\"even_inv_fq_gt0\":{},\"odd_inv_fq3_gt0\":{},\"even_inv_fq3_gt0\":{},\"odd_v4_fq3\":{},\"even_v4_fq3\":{},\"odd_quot_match_te\":{},\"even_quot_match_te\":{},\"odd_aut_inexact\":{},\"even_aut_inexact\":{},\"odd_any_nontriv\":{},\"even_any_nontriv\":{},\"odd_nontriv_fraction\":{:.6},\"even_nontriv_fraction\":{:.6},\"gcd_all_ok\":{},\"witness_odd\":\"{}\",\"witness_odd_nontriv\":\"{}\",\"elapsed_ms\":{}}}",
        q_u8, seed, trials, smooth_seen, slice_seen,
        matched_odd_seen, matched_even_seen,
        matched_odd_traces.len(), matched_even_traces.len(),
        audited_odd, audited_even,
        odd_aut_fq_gt1, even_aut_fq_gt1,
        odd_aut3_div, even_aut3_div,
        odd_inv_fq_gt0, even_inv_fq_gt0,
        odd_inv_fq3_gt0, even_inv_fq3_gt0,
        odd_v4_fq3, even_v4_fq3,
        odd_quot_match_te, even_quot_match_te,
        odd_aut_inexact, even_aut_inexact,
        odd_any_nontriv, even_any_nontriv,
        odd_nontriv_frac, even_nontriv_frac,
        gcd_all_ok,
        witness_odd.unwrap_or_default(),
        witness_odd_nontriv.unwrap_or_default(),
        elapsed_ms
    )
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mode = args.get(1).map(|s| s.as_str()).unwrap_or("full");
    let out_path = args.get(2).map(|s| s.as_str());

    let json = match mode {
        "full" => {
            let q2 = run_q2_exhaustive();
            let q3 = run_odd_q_audit(3, 20261222301, 300_000, 200, 200);
            let q5 = run_odd_q_audit(5, 20261222501, 300_000, 120, 120);
            let q7 = run_odd_q_audit(7, 20261222701, 300_000, 60, 60);
            let c3 = run_ciani_census(3);
            let c5 = run_ciani_census(5);
            let c7 = run_ciani_census(7);
            let (p3_ok, p3) = planted_ciani_control(3);
            let (p5_ok, p5) = planted_ciani_control(5);
            let (p7_ok, p7) = planted_ciani_control(7);
            format!(
                "{{\n  \"experiment_id\": \"QUARTIC-ISOGENY-BRIDGE-N3-20261222\",\n  \"falsifier_threshold_aut_fraction\": 0.20,\n  \"planted_ciani_all_ok\": {},\n  \"planted_ciani\": [{}, {}, {}],\n  \"ciani_census\": [{}, {}, {}],\n  \"quartic_audit\": [{}, {}, {}, {}]\n}}\n",
                p3_ok && p5_ok && p7_ok, p3, p5, p7, c3, c5, c7, q2, q3, q5, q7
            )
        }
        "aa-q5-1" => format!("{{\n  \"mode\": \"aa-q5-replay\",\n  \"result\": {}\n}}\n", run_odd_q_audit(5, 20261222501, 300_000, 120, 120)),
        "aa-q5-rep" => format!("{{\n  \"mode\": \"aa-q5-replicate\",\n  \"result\": {}\n}}\n", run_odd_q_audit(5, 20261222502, 300_000, 120, 120)),
        other => panic!("unknown mode: {other}"),
    };

    if let Some(p) = out_path {
        fs::write(p, &json).expect("write output json");
    } else {
        print!("{json}");
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_field_irreducibility() {
        for q in [2u8, 3, 5, 7] {
            let f = Fq::new(q);
            assert!(f.is_irreducible_deg2(f.p2[0], f.p2[1]), "p2 reducible for q={q}");
            assert!(f.is_irreducible_deg3(f.p3[0], f.p3[1], f.p3[2]), "p3 reducible for q={q}");
        }
    }

    #[test]
    fn test_klein_quartic_aut_fq2() {
        // Klein quartic X^3Y + Y^3Z + Z^3X = 0 over F_2 has |Aut_{F_2}| = 3 (cyclic shift;
        // full PSL_2(7) of order 168 is defined over F_8, not F_2).
        let f = Fq::new(2);
        let mut c = [0u8; 15];
        c[1] = 1;  // X^3Y
        c[11] = 1; // Y^3Z
        c[9] = 1;  // XZ^3
        assert_eq!(aut_fq_bruteforce(&f, &c), 3);
        // The unique PGL_3(2)-invariant smooth quartic over F_2 has |Aut_{F_2}| = 168.
        let mut inv168 = [0u8; 15];
        inv168[0] = 1; inv168[10] = 1; inv168[14] = 1; // X^4 + Y^4 + Z^4
        inv168[3] = 1; inv168[5] = 1; inv168[12] = 1;  // X^2Y^2 + X^2Z^2 + Y^2Z^2
        inv168[4] = 1; inv168[7] = 1; inv168[8] = 1;   // X^2YZ + XY^2Z + XYZ^2
        assert_eq!(aut_fq_bruteforce(&f, &inv168), 168);
    }

    #[test]
    fn test_fermat_quartic_aut_and_involutions() {
        // X^4 + Y^4 + Z^4 = 0 over F_5 has coordinate sign flips + permutations
        let f = Fq::new(5);
        let t = Fq3Table::new(&f);
        let mut c = [0u8; 15];
        c[0] = 1; c[10] = 1; c[14] = 1;
        let (_n1, pts) = count_and_smooth_fq(&f, &c).expect("smooth over F_5");
        let inv = find_involutions_fq3(&f, &t, &c, 0);
        // Over F_5, X^4+Y^4+Z^4 has at least 3 coordinate involutions X->-X, Y->-Y, Z->-Z
        assert!(inv.inv_fq >= 3, "inv_fq={}", inv.inv_fq);
        assert!(inv.has_v4_fq);
        let _ = pts;
    }

    #[test]
    fn test_ciani_planted_controls() {
        for q in [3u8, 5, 7] {
            let (ok, desc) = planted_ciani_control(q);
            assert!(ok, "planted Ciani control failed for q={q}: {desc}");
        }
    }

    #[test]
    fn test_ciani_homology_matches_exact_q5() {
        // Verify that a randomly conjugated Ciani curve preserves inv_fq >= 3 and has_v4_fq
        let f = Fq::new(5);
        let t = Fq3Table::new(&f);
        let c = ciani_to_quartic(1, 2, 3, 1, 2, 1);
        assert!(ciani_is_smooth_exact(&f, 1, 2, 3, 1, 2, 1));
        let m = [[1u8, 2, 1], [0, 1, 3], [2, 1, 1]];
        assert_ne!(mat_det3(&f, &m), 0);
        let c_conj = compose_quartic(&f, &c, &m);
        let inv = find_involutions_fq3(&f, &t, &c_conj, 0);
        assert!(inv.inv_fq >= 3, "conjugated Ciani lost involutions: inv_fq={}", inv.inv_fq);
        assert!(inv.has_v4_fq, "conjugated Ciani lost V_4");
    }
}
