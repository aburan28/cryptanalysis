//! Port of Lean `Moment.Transfer` / `pathTotal` over the Gaussian-integer
//! residue ring `Z[i]/(2^k)` (certified/auxiliary/Moment.lean).

use num_bigint::{BigInt, Sign};
use num_traits::Zero;

use crate::cryptanalysis::ecc2k130_l12_gaussian_int::{reduce_gaussian, GaussianInt};

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct GMod {
    pub k: u64,
    pub z: GaussianInt,
}

impl GMod {
    pub fn new(k: u64, z: GaussianInt) -> Self {
        Self { k, z: reduce_gaussian(k, &z) }
    }
    pub fn from_i64(k: u64, re: i64, im: i64) -> Self {
        Self::new(k, GaussianInt::new(BigInt::from(re), BigInt::from(im)))
    }
    pub fn zero(k: u64) -> Self { Self::new(k, GaussianInt::zero()) }
    pub fn add(&self, o: &Self) -> Self {
        debug_assert_eq!(self.k, o.k);
        Self::new(self.k, self.z.add(&o.z))
    }
    pub fn mul(&self, o: &Self) -> Self {
        debug_assert_eq!(self.k, o.k);
        Self::new(self.k, self.z.mul(&o.z))
    }
    pub fn is_zero(&self) -> bool {
        self.z.re.is_zero() && self.z.im.is_zero()
    }
}

/// Nested transfer matrix: `blocks[F][G]` is a `slots x slots` matrix over
/// the Gaussian residue ring.
#[derive(Clone, Debug)]
pub struct Transfer {
    pub k: u64,
    pub states: usize,
    pub slots: usize,
    pub blocks: Vec<Vec<Vec<Vec<GMod>>>>,
}

impl Transfer {
    pub fn zero(k: u64, states: usize, slots: usize) -> Self {
        let zero_block = vec![vec![GMod::zero(k); slots]; slots];
        Self {
            k,
            states,
            slots,
            blocks: vec![vec![zero_block; states]; states],
        }
    }

    pub fn identity(k: u64, states: usize, slots: usize) -> Self {
        let mut t = Self::zero(k, states, slots);
        for s in 0..states {
            for i in 0..slots {
                t.blocks[s][s][i][i] = GMod::from_i64(k, 1, 0);
            }
        }
        t
    }

    pub fn mul(&self, other: &Self) -> Result<Self, String> {
        if self.states != other.states || self.slots != other.slots || self.k != other.k {
            return Err("transfer dimension/modulus mismatch".into());
        }
        let n = self.states;
        let sl = self.slots;
        let mut out = Self::zero(self.k, n, sl);
        for f in 0..n {
            for g in 0..n {
                for h in 0..n {
                    // block matrix multiply
                    for i in 0..sl {
                        for j in 0..sl {
                            let mut acc = GMod::zero(self.k);
                            for t in 0..sl {
                                let prod = self.blocks[f][h][i][t].mul(&other.blocks[h][g][t][j]);
                                acc = acc.add(&prod);
                            }
                            out.blocks[f][g][i][j] = out.blocks[f][g][i][j].add(&acc);
                        }
                    }
                }
            }
        }
        Ok(out)
    }

    pub fn pow(&self, mut e: usize) -> Result<Self, String> {
        let mut base = self.clone();
        let mut acc = Self::identity(self.k, self.states, self.slots);
        while e > 0 {
            if e & 1 == 1 { acc = acc.mul(&base)?; }
            base = base.mul(&base)?;
            e >>= 1;
        }
        Ok(acc)
    }

    pub fn apply_block_vec(&self, state_f: usize, state_g: usize, v: &[GMod]) -> Result<Vec<GMod>, String> {
        if v.len() != self.slots { return Err("vector length mismatch".into()); }
        let mut out = vec![GMod::zero(self.k); self.slots];
        for i in 0..self.slots {
            let mut acc = GMod::zero(self.k);
            for j in 0..self.slots {
                acc = acc.add(&self.blocks[state_f][state_g][i][j].mul(&v[j]));
            }
            out[i] = acc;
        }
        Ok(out)
    }
}

/// Port of Lean `Moment.pathTotal`: sum over zero-dimensional states `G` of
/// `(E^steps)[whole][G] * V[G]`, then sum the first `slots_to_sum` root slots.
pub fn path_total(
    steps: usize,
    e: &Transfer,
    v: &[Vec<GMod>],
    root_state: usize,
    zero_states: &[usize],
    slots_to_sum: usize,
) -> Result<GMod, String> {
    if v.len() != e.states || slots_to_sum > e.slots {
        return Err("path_total dimension mismatch".into());
    }
    let power = e.pow(steps)?;
    let mut total = GMod::zero(e.k);
    for j in 0..slots_to_sum {
        let mut slot_acc = GMod::zero(e.k);
        for &g in zero_states {
            if g >= e.states { return Err("zero-state index out of range".into()); }
            let vec = power.apply_block_vec(root_state, g, &v[g])?;
            slot_acc = slot_acc.add(&vec[j]);
        }
        total = total.add(&slot_acc);
    }
    Ok(total)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn small_transfer(k: u64) -> Transfer {
        // 2 states, 2 slots. Nonzero edges 0->1 and 1->1, with simple blocks.
        let mut e = Transfer::zero(k, 2, 2);
        e.blocks[0][1] = vec![
            vec![GMod::from_i64(k, 1, 0), GMod::from_i64(k, 1, -1)],
            vec![GMod::from_i64(k, 0, 1), GMod::from_i64(k, 2, 0)],
        ];
        e.blocks[1][1] = vec![
            vec![GMod::from_i64(k, 1, 1), GMod::from_i64(k, 0, 0)],
            vec![GMod::from_i64(k, 0, 0), GMod::from_i64(k, 1, -1)],
        ];
        e
    }

    #[test]
    fn transfer_power_and_path_total_ring_identities() {
        let k = 5u64;
        let e = small_transfer(k);
        // Identity power zero.
        let p0 = e.pow(0).unwrap();
        let v0 = vec![GMod::from_i64(k, 3, 2), GMod::from_i64(k, -1, 4)];
        assert_eq!(p0.apply_block_vec(0, 0, &v0).unwrap(), v0);
        // Matrix associativity for a small case: E^2 = E*E.
        let p2 = e.pow(2).unwrap();
        let pm = e.mul(&e).unwrap();
        assert_eq!(p2.blocks, pm.blocks);
        // path_total with zero state 1 and root 0.
        let v = vec![
            vec![GMod::zero(k), GMod::zero(k)],
            vec![GMod::from_i64(k, 1, 0), GMod::from_i64(k, 0, 1)],
        ];
        let total = path_total(2, &e, &v, 0, &[1], 2).unwrap();
        // Direct expansion of (E^2)[0][1] * V[1] summed over two slots.
        let p = e.pow(2).unwrap();
        let vec = p.apply_block_vec(0, 1, &v[1]).unwrap();
        let direct = vec[0].add(&vec[1]);
        assert_eq!(total, direct);
    }
}
