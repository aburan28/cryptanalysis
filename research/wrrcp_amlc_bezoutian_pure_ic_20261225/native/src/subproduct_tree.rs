//! Binary Subproduct-Tree Fast Multipoint Evaluation (`multipoint_eval`)
//! and Simultaneous Univariate Divisor Modular Reduction (`simultaneous_remainders`).

use crate::fp_curve::{negmod, uni_divrem, uni_mul, uni_trim, UniPoly};

#[derive(Clone, Debug)]
pub struct PolyProductTree {
    pub poly: UniPoly,
    pub left: Option<Box<PolyProductTree>>,
    pub right: Option<Box<PolyProductTree>>,
    pub leaf_index: Option<usize>,
}

impl PolyProductTree {
    pub fn from_divisors(divisors: &[UniPoly], p: u64) -> Option<Self> {
        if divisors.is_empty() {
            return None;
        }
        fn build_range(divs: &[UniPoly], lo: usize, hi: usize, p: u64) -> PolyProductTree {
            if lo + 1 == hi {
                return PolyProductTree {
                    poly: divs[lo].clone(),
                    left: None,
                    right: None,
                    leaf_index: Some(lo),
                };
            }
            let mid = lo + (hi - lo) / 2;
            let l = build_range(divs, lo, mid, p);
            let r = build_range(divs, mid, hi, p);
            let prod = uni_mul(&l.poly, &r.poly, p);
            PolyProductTree {
                poly: prod,
                left: Some(Box::new(l)),
                right: Some(Box::new(r)),
                leaf_index: None,
            }
        }
        Some(build_range(divisors, 0, divisors.len(), p))
    }

    pub fn from_points(xs: &[u64], p: u64) -> Option<Self> {
        let divs: Vec<UniPoly> = xs.iter().map(|&x| vec![negmod(x, p), 1u64]).collect();
        Self::from_divisors(&divs, p)
    }

    /// Reduce `f(X)` simultaneously modulo all leaf divisors in `O((deg f + D_tot) log^2 M)` ops.
    /// Short-circuits with `0` divisions at internal nodes whenever `deg(cur) < deg(node.poly)`.
    pub fn simultaneous_remainders(&self, f: &[u64], n_leaves: usize, p: u64) -> Vec<UniPoly> {
        let mut out = vec![Vec::new(); n_leaves];
        fn descend(node: &PolyProductTree, cur: &[u64], p: u64, out: &mut [UniPoly]) {
            if cur.is_empty() {
                return;
            }
            let rem_cow: UniPoly;
            let rem_ref: &[u64] = if cur.len() < node.poly.len() {
                cur
            } else {
                rem_cow = uni_divrem(cur, &node.poly, p).1;
                &rem_cow
            };
            if let Some(idx) = node.leaf_index {
                out[idx] = rem_ref.to_vec();
                return;
            }
            if rem_ref.len() == 1 {
                // Constant remainder broadcasts unchanged to every leaf in this subtree!
                fn fill_const(n: &PolyProductTree, c: u64, out: &mut [UniPoly]) {
                    if let Some(idx) = n.leaf_index {
                        out[idx] = vec![c];
                        return;
                    }
                    if let Some(ref l) = n.left {
                        fill_const(l, c, out);
                    }
                    if let Some(ref r) = n.right {
                        fill_const(r, c, out);
                    }
                }
                fill_const(node, rem_ref[0], out);
                return;
            }
            if let Some(ref l) = node.left {
                descend(l, rem_ref, p, out);
            }
            if let Some(ref r) = node.right {
                descend(r, rem_ref, p, out);
            }
        }
        let f_trim = uni_trim(f.to_vec());
        descend(self, &f_trim, p, &mut out);
        out
    }

    /// Evaluate `f(X)` at all `n_leaves` points of a linear-factor subproduct tree.
    pub fn multipoint_eval(&self, f: &[u64], n_leaves: usize, p: u64) -> Vec<u64> {
        self.simultaneous_remainders(f, n_leaves, p)
            .into_iter()
            .map(|r| r.first().copied().unwrap_or(0))
            .collect()
    }
}
