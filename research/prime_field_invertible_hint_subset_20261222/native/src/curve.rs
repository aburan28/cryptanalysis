//! Ordinary prime-order short-Weierstrass elliptic curves `E(F_p)`, discrete-log
//! graph `Gamma_E`, and pairing-preserving generic-group permutation nulls `Gamma_perm`.

use crate::fp::{is_prime_u32, FpTables, SplitMix64};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Pt {
    Infinity,
    Affine { x: u16, y: u16 },
}

#[derive(Clone, Debug)]
pub struct OrdinaryCurve {
    pub p: u16,
    pub a: u16,
    pub b: u16,
    pub j_inv: u16,
    pub order_n: u32,
    pub trace_t: i32,
    pub gen_x: u16,
    pub gen_y: u16,
    /// Discrete-log graph ordered by scalar `k = 1..(n-1)`:
    /// index `k - 1` stores `[k]G = (pts_x[k-1], pts_y[k-1])` with log `k`.
    pub pts_x: Vec<u16>,
    pub pts_y: Vec<u16>,
    pub logs_k: Vec<u32>,
}

impl OrdinaryCurve {
    pub fn add_pts(&self, fp: &FpTables, p1: Pt, p2: Pt) -> Pt {
        match (p1, p2) {
            (Pt::Infinity, q) => q,
            (p, Pt::Infinity) => p,
            (Pt::Affine { x: x1, y: y1 }, Pt::Affine { x: x2, y: y2 }) => {
                if x1 == x2 {
                    if fp.add(y1, y2) == 0 {
                        return Pt::Infinity;
                    }
                    // Tangent: lambda = (3 x1^2 + a) / (2 y1)
                    let x1_sq = fp.mul(x1, x1);
                    let three_x1_sq = fp.add(fp.add(x1_sq, x1_sq), x1_sq);
                    let num = fp.add(three_x1_sq, self.a);
                    let den = fp.add(y1, y1);
                    let lam = fp.mul(num, fp.inv[den as usize]);
                    let x3 = fp.sub(fp.sub(fp.mul(lam, lam), x1), x2);
                    let y3 = fp.sub(fp.mul(lam, fp.sub(x1, x3)), y1);
                    Pt::Affine { x: x3, y: y3 }
                } else {
                    let num = fp.sub(y2, y1);
                    let lam = fp.mul(
                        num,
                        fp.inv_diff[(x2 as usize) * (self.p as usize) + (x1 as usize)],
                    );
                    let x3 = fp.sub(fp.sub(fp.mul(lam, lam), x1), x2);
                    let y3 = fp.sub(fp.mul(lam, fp.sub(x1, x3)), y1);
                    Pt::Affine { x: x3, y: y3 }
                }
            }
        }
    }

    /// Deterministically select an ordinary prime-order non-anomalous curve
    /// `E_{a,b} / F_p` (`j not in {0, 1728}`, `n` prime, `n != p`, `t_E != 0 mod p`,
    /// and `j != forbidden_j` when separating Stream A' from Stream A).
    pub fn select_deterministic(
        fp: &FpTables,
        seed: u64,
        forbidden_j: Option<u16>,
    ) -> Self {
        let p = fp.p;
        let pu = p as usize;
        let mut sq_count = vec![0u8; pu];
        let mut sqrt_rep = vec![0u16; pu];
        sq_count[0] = 1;
        for y in 1..=((pu - 1) / 2) {
            let y2 = (y * y) % pu;
            sq_count[y2] = 2;
            sqrt_rep[y2] = y as u16;
        }

        let mut rng = SplitMix64::new(seed);
        let j_1728 = (1728u32 % (p as u32)) as u16;

        for _attempt in 0..200_000 {
            let a = (rng.gen_range(pu - 1) + 1) as u16;
            let b = (rng.gen_range(pu - 1) + 1) as u16;
            let a3 = fp.mul(fp.mul(a, a), a);
            let b2 = fp.mul(b, b);
            let four_a3 = fp.mul(4 % p, a3);
            let twentyseven_b2 = fp.mul(27 % p, b2);
            let disc_core = fp.add(four_a3, twentyseven_b2);
            if disc_core == 0 {
                continue;
            }
            let j_inv = fp.mul(fp.mul(j_1728, four_a3), fp.inv[disc_core as usize]);
            if j_inv == 0 || j_inv == j_1728 {
                continue;
            }
            if let Some(fj) = forbidden_j {
                if j_inv == fj {
                    continue;
                }
            }

            let mut order_n = 1u32;
            for x in 0..p {
                let rhs = fp.add(fp.mul(fp.mul(x, x), x), fp.add(fp.mul(a, x), b));
                order_n += sq_count[rhs as usize] as u32;
            }
            let trace_t = (p as i32) + 1 - (order_n as i32);
            if order_n == (p as u32) || trace_t.rem_euclid(p as i32) == 0 {
                continue;
            }
            if !is_prime_u32(order_n) {
                continue;
            }

            // Pick first seeded non-identity point G on E(F_p)
            let (gen_x, gen_y) = loop {
                let x = rng.gen_range(pu) as u16;
                let rhs = fp.add(fp.mul(fp.mul(x, x), x), fp.add(fp.mul(a, x), b));
                if sq_count[rhs as usize] > 0 {
                    let mut y = sqrt_rep[rhs as usize];
                    if y != 0 && (rng.next_u64() & 1) == 1 {
                        y = p - y;
                    }
                    break (x, y);
                }
            };

            let m = (order_n - 1) as usize;
            let mut curve = Self {
                p,
                a,
                b,
                j_inv,
                order_n,
                trace_t,
                gen_x,
                gen_y,
                pts_x: Vec::with_capacity(m),
                pts_y: Vec::with_capacity(m),
                logs_k: Vec::with_capacity(m),
            };

            let g = Pt::Affine { x: gen_x, y: gen_y };
            let mut cur = Pt::Infinity;
            for k in 1..order_n {
                cur = curve.add_pts(fp, cur, g);
                match cur {
                    Pt::Affine { x, y } => {
                        let lhs = fp.mul(y, y);
                        let rhs = fp.add(fp.mul(fp.mul(x, x), x), fp.add(fp.mul(a, x), b));
                        assert_eq!(lhs, rhs, "curve point off Weierstrass equation");
                        curve.pts_x.push(x);
                        curve.pts_y.push(y);
                        curve.logs_k.push(k);
                    }
                    Pt::Infinity => panic!("generator hit infinity before prime order n"),
                }
            }
            assert_eq!(
                curve.add_pts(fp, cur, g),
                Pt::Infinity,
                "[n]G must equal O"
            );
            return curve;
        }
        panic!("failed to select ordinary prime-order curve for p={p}");
    }

    /// Generate a pairing-preserving generic-group relabelling `Gamma_perm` (`NULL-1` of
    /// `H-ECDLP-f6a43a`): permutes the `(n - 1) / 2` negation pairs `{k, n - k}` across
    /// the `(n - 1) / 2` affine `x`-fibers `{[j]G, [n - j]G}` with independent intra-fiber
    /// sign flips, preserving `log(-P) = n - log(P)` identically.
    pub fn generate_pairing_preserving_null(&self, rng: &mut SplitMix64) -> Vec<u32> {
        let n = self.order_n;
        let m = (n - 1) as usize;
        let half = m / 2;
        let mut pair_scalars: Vec<u32> = (1..=(half as u32)).collect();
        rng.shuffle(&mut pair_scalars);

        let mut perm_logs = vec![0u32; m];
        for (idx, &s) in pair_scalars.iter().enumerate() {
            let flip = (rng.next_u64() & 1) == 1;
            let (k_pos, k_neg) = if flip { (n - s, s) } else { (s, n - s) };
            // Index `idx` corresponds to `[idx + 1]G`, and `m - 1 - idx` to `[n - (idx + 1)]G`.
            perm_logs[idx] = k_pos;
            perm_logs[m - 1 - idx] = k_neg;
        }
        perm_logs
    }
}
