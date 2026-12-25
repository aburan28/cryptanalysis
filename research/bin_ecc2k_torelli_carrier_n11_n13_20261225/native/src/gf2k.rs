#![forbid(unsafe_code)]

//! Exact F_2[x] polynomial arithmetic and F_{2^d} finite field tables (d = 1..15)
//! with precomputed Frobenius-orbit place representatives and depressed-cubic tables.

/// Degree of a nonzero binary polynomial encoded in bits (-1 for 0).
#[inline]
pub fn pdeg(a: u64) -> i32 {
    if a == 0 {
        -1
    } else {
        63 - a.leading_zeros() as i32
    }
}

/// Carry-less polynomial multiplication in F_2[x].
#[inline]
pub fn pmul(mut a: u64, mut b: u64) -> u64 {
    let mut r = 0u64;
    while b != 0 {
        if (b & 1) != 0 {
            r ^= a;
        }
        a <<= 1;
        b >>= 1;
    }
    r
}

/// Polynomial GCD in F_2[x].
#[inline]
pub fn pgcd(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let db = pdeg(b);
        while a != 0 {
            let da = pdeg(a);
            if da < db {
                break;
            }
            a ^= b << (da - db);
        }
        core::mem::swap(&mut a, &mut b);
    }
    a
}

/// Formal derivative in F_2[x]: keeps odd-degree terms shifted down by 1.
#[inline]
pub fn pderiv(a: u64) -> u64 {
    (a >> 1) & 0x5555_5555_5555_5555u64
}

/// Bit-reversal of degree-n polynomial coefficients: x^n * a(1/x).
#[inline]
pub fn preverse(a: u64, n: usize) -> u64 {
    let mut r = 0u64;
    for i in 0..=n {
        if ((a >> i) & 1) != 0 {
            r |= 1u64 << (n - i);
        }
    }
    r
}

/// Maximum polynomial power degree we precompute per Frobenius place (2*14 + 2 = 30).
pub const MAX_POW_DEG: usize = 30;

/// One Frobenius-orbit representative alpha in F_{2^d} of exact degree d.
#[derive(Clone, Debug)]
pub struct PlaceRep {
    pub pows: [u16; MAX_POW_DEG + 1],
}

/// Finite field F_{2^d} (1 <= d <= 15) with log/exp/inv/inv_sq/sqrt/trace/cubic tables.
#[derive(Clone, Debug)]
pub struct Field2k {
    pub d: usize,
    #[cfg(test)]
    pub q: usize,
    pub qm1: usize,
    pub exp: Vec<u16>,
    pub log: Vec<u16>,
    pub inv: Vec<u16>,
    pub inv_sq: Vec<u16>,
    pub sqrt: Vec<u16>,
    pub trace: Vec<u8>,
    /// For C in F_{2^d}, number of roots in F_{2^d} of v^3 + v + C = 0 (in {0, 1, 3} for C != 0).
    pub cubic_roots: Vec<u8>,
    /// All Frobenius-orbit representatives of exact degree d (count = I_2(d)).
    pub places: Vec<PlaceRep>,
}

/// Primitive polynomials over F_2 for degrees d = 1..15.
const PRIMITIVE_POLYS: [u32; 16] = [
    0,
    0b11,                // d=1:  x + 1
    0b111,               // d=2:  x^2 + x + 1
    0b1011,              // d=3:  x^3 + x + 1
    0b10011,             // d=4:  x^4 + x + 1
    0b100101,            // d=5:  x^5 + x^2 + 1
    0b1000011,           // d=6:  x^6 + x + 1
    0b10000011,          // d=7:  x^7 + x + 1
    0b100011101,         // d=8:  x^8 + x^4 + x^3 + x^2 + 1
    0b1000010001,        // d=9:  x^9 + x^4 + 1
    0b10000001001,       // d=10: x^10 + x^3 + 1
    0b100000000101,      // d=11: x^11 + x^2 + 1
    0b1000001010011,     // d=12: x^12 + x^6 + x^4 + x + 1
    0b10000000011011,    // d=13: x^13 + x^4 + x^3 + x + 1
    0b100000000101011,   // d=14: x^14 + x^5 + x^3 + x + 1
    0b1000000000000011,  // d=15: x^15 + x + 1
];

impl Field2k {
    pub fn new(d: usize) -> Self {
        assert!((1..=15).contains(&d), "Field2k supports d in 1..=15");
        let q = 1usize << d;
        let qm1 = q - 1;
        let mod_poly = PRIMITIVE_POLYS[d];

        let mut exp = vec![0u16; 2 * q];
        let mut log = vec![0u16; q];
        let mut seen = vec![false; q];

        let mut x: u32 = 1;
        for i in 0..qm1 {
            assert!(!seen[x as usize], "polynomial for d={d} is not primitive");
            seen[x as usize] = true;
            exp[i] = x as u16;
            exp[i + qm1] = x as u16;
            log[x as usize] = i as u16;
            x <<= 1;
            if (x & (q as u32)) != 0 {
                x ^= mod_poly;
            }
        }
        assert_eq!(x, 1, "x^(2^d-1) != 1 for d={d}");

        let mut inv = vec![0u16; q];
        let mut inv_sq = vec![0u16; q];
        let mut sqrt = vec![0u16; q];
        for a in 1..q {
            let la = log[a] as usize;
            let li = if la == 0 { 0 } else { qm1 - la };
            inv[a] = exp[li];
            let lsq = (2 * li) % qm1;
            inv_sq[a] = exp[lsq];
            // sqrt(a) = a^(2^(d-1)) -> log = (la * 2^(d-1)) % (2^d - 1)
            let ls = if la.is_multiple_of(2) {
                la / 2
            } else {
                (la + qm1) / 2
            };
            sqrt[a] = exp[ls % qm1];
        }

        // Absolute trace Tr_{F_{2^d}/F_2}(a) = sum_{i=0}^{d-1} a^(2^i)
        let mut trace = vec![0u8; q];
        for (a, tr_slot) in trace.iter_mut().enumerate().skip(1) {
            let mut acc = 0u16;
            let mut cur = a as u16;
            for _ in 0..d {
                acc ^= cur;
                let lc = log[cur as usize] as usize;
                cur = exp[(2 * lc) % qm1];
            }
            assert!(acc <= 1, "trace not in F_2 for d={d}");
            *tr_slot = acc as u8;
        }

        // Depressed cubic root-count lookup: v^3 + v + C = 0
        let mut cubic_roots = vec![0u8; q];
        for (v, &lv_raw) in log.iter().enumerate() {
            let v3 = if v == 0 {
                0u16
            } else {
                let lv = lv_raw as usize;
                exp[(3 * lv) % qm1]
            };
            let c = (v3 ^ (v as u16)) as usize;
            cubic_roots[c] += 1;
        }

        // Frobenius-orbit representatives of exact degree d
        let mut places = Vec::new();
        for a in 0..q {
            let mut cur = a as u16;
            let mut is_min = true;
            let mut period = 0usize;
            for step in 1..=d {
                cur = if cur == 0 {
                    0
                } else {
                    let lc = log[cur as usize] as usize;
                    exp[(2 * lc) % qm1]
                };
                if (cur as usize) < a {
                    is_min = false;
                    break;
                }
                if cur == a as u16 {
                    period = step;
                    break;
                }
            }
            if is_min && period == d {
                let mut pows = [0u16; MAX_POW_DEG + 1];
                pows[0] = 1;
                if a != 0 {
                    let la = log[a] as usize;
                    for (j, slot) in pows.iter_mut().enumerate().skip(1) {
                        *slot = exp[(j * la) % qm1];
                    }
                }
                places.push(PlaceRep { pows });
            }
        }

        Self {
            d,
            #[cfg(test)]
            q,
            qm1,
            exp,
            log,
            inv,
            inv_sq,
            sqrt,
            trace,
            cubic_roots,
            places,
        }
    }

    #[inline]
    pub fn mul(&self, a: u16, b: u16) -> u16 {
        if a == 0 || b == 0 {
            0
        } else {
            self.exp[self.log[a as usize] as usize + self.log[b as usize] as usize]
        }
    }

    #[inline]
    pub fn sq(&self, a: u16) -> u16 {
        if a == 0 {
            0
        } else {
            let la = self.log[a as usize] as usize;
            self.exp[la + la]
        }
    }

    #[inline]
    pub fn div(&self, a: u16, b: u16) -> u16 {
        if a == 0 {
            0
        } else {
            let la = self.log[a as usize] as usize;
            let lb = self.log[b as usize] as usize;
            self.exp[la + self.qm1 - lb]
        }
    }

    /// Evaluate binary polynomial `poly` (bits = coefficients) at precomputed powers.
    #[inline]
    pub fn eval_poly_pows(mut poly: u64, pows: &[u16; MAX_POW_DEG + 1]) -> u16 {
        let mut acc = 0u16;
        while poly != 0 {
            let j = poly.trailing_zeros() as usize;
            acc ^= pows[j];
            poly &= poly - 1;
        }
        acc
    }

    /// Evaluate binary polynomial `poly` at an arbitrary element x in F_{2^d}.
    #[cfg(test)]
    #[inline]
    pub fn eval_poly(&self, poly: u64, x: u16) -> u16 {
        if poly == 0 {
            return 0;
        }
        if x == 0 {
            return (poly & 1) as u16;
        }
        let lx = self.log[x as usize] as usize;
        let mut m = poly;
        let mut acc = 0u16;
        while m != 0 {
            let j = m.trailing_zeros() as usize;
            acc ^= self.exp[(j * lx) % self.qm1];
            m &= m - 1;
        }
        acc
    }
}

/// Collection of fields F_{2^1} .. F_{2^max_d}.
pub struct FieldTower {
    /// fields[d] is Field2k(d) for d = 1..=max_d (index 0 unused dummy).
    pub fields: Vec<Field2k>,
}

impl FieldTower {
    pub fn new(max_d: usize) -> Self {
        let mut fields = Vec::with_capacity(max_d + 1);
        // Dummy index 0 (clone of d=1, never read directly via d>=1)
        fields.push(Field2k::new(1));
        for d in 1..=max_d {
            fields.push(Field2k::new(d));
        }
        Self { fields }
    }

    #[inline]
    pub fn get(&self, d: usize) -> &Field2k {
        &self.fields[d]
    }
}

/// Deterministic SplitMix64 PRNG (zero dependencies, bounded, reproducible).
#[derive(Clone, Debug)]
pub struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    #[inline]
    pub fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    #[inline]
    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
}
