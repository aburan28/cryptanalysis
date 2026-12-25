use crate::{AffinePoint, CurveFp, OpCounter, mod_add, mod_inv, mod_mul, mod_neg, mod_sub};

#[inline]
pub fn poly_trim(p: &mut Vec<u64>) {
    while p.last() == Some(&0) {
        p.pop();
    }
}

pub fn poly_degree(p: &[u64]) -> isize {
    for (idx, &c) in p.iter().enumerate().rev() {
        if c != 0 {
            return idx as isize;
        }
    }
    -1
}

pub fn poly_add(a: &[u64], b: &[u64], prime: u64, ops: &mut OpCounter) -> Vec<u64> {
    let n = a.len().max(b.len());
    let mut out = vec![0u64; n];
    for (i, slot) in out.iter_mut().enumerate() {
        let av = a.get(i).copied().unwrap_or(0);
        let bv = b.get(i).copied().unwrap_or(0);
        *slot = mod_add(av, bv, prime);
    }
    ops.fp_add += n as u64;
    poly_trim(&mut out);
    out
}

pub fn poly_sub(a: &[u64], b: &[u64], prime: u64, ops: &mut OpCounter) -> Vec<u64> {
    let n = a.len().max(b.len());
    let mut out = vec![0u64; n];
    for (i, slot) in out.iter_mut().enumerate() {
        let av = a.get(i).copied().unwrap_or(0);
        let bv = b.get(i).copied().unwrap_or(0);
        *slot = mod_sub(av, bv, prime);
    }
    ops.fp_add += n as u64;
    poly_trim(&mut out);
    out
}

fn poly_mul_schoolbook(a: &[u64], b: &[u64], prime: u64, ops: &mut OpCounter) -> Vec<u64> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let la = a.len();
    let lb = b.len();
    let mut acc = vec![0u128; la + lb - 1];
    for (i, &ai) in a.iter().enumerate() {
        let ai128 = ai as u128;
        for (j, &bj) in b.iter().enumerate() {
            acc[i + j] += ai128 * (bj as u128);
        }
    }
    ops.fp_mul += (la * lb) as u64;
    ops.fp_add += ((la - 1) * (lb - 1)) as u64;
    let p128 = prime as u128;
    let mut out: Vec<u64> = acc.into_iter().map(|v| (v % p128) as u64).collect();
    poly_trim(&mut out);
    out
}

/// Fast univariate polynomial multiplication over F_p (Karatsuba above cutoff 32, schoolbook below).
pub fn poly_mul(a: &[u64], b: &[u64], prime: u64, ops: &mut OpCounter) -> Vec<u64> {
    const KARATSUBA_CUTOFF: usize = 32;
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    if a.len().min(b.len()) <= KARATSUBA_CUTOFF {
        return poly_mul_schoolbook(a, b, prime, ops);
    }
    let m = a.len().max(b.len()) / 2;
    let (a0, a1) = if a.len() > m {
        (&a[..m], &a[m..])
    } else {
        (a, &[][..])
    };
    let (b0, b1) = if b.len() > m {
        (&b[..m], &b[m..])
    } else {
        (b, &[][..])
    };

    let mut a0_trim = a0.to_vec();
    poly_trim(&mut a0_trim);
    let mut b0_trim = b0.to_vec();
    poly_trim(&mut b0_trim);

    let z0 = poly_mul(&a0_trim, &b0_trim, prime, ops);
    let z2 = poly_mul(a1, b1, prime, ops);
    let asum = poly_add(&a0_trim, a1, prime, ops);
    let bsum = poly_add(&b0_trim, b1, prime, ops);
    let z1_raw = poly_mul(&asum, &bsum, prime, ops);
    let z1_sub = poly_sub(&z1_raw, &z0, prime, ops);
    let z1 = poly_sub(&z1_sub, &z2, prime, ops);

    let total_len = (a.len() + b.len()).saturating_sub(1);
    let mut out = vec![0u64; total_len];
    for (i, &c) in z0.iter().enumerate() {
        if i < out.len() {
            out[i] = mod_add(out[i], c, prime);
        }
    }
    for (i, &c) in z1.iter().enumerate() {
        let idx = i + m;
        if idx < out.len() {
            out[idx] = mod_add(out[idx], c, prime);
            ops.fp_add += 1;
        }
    }
    for (i, &c) in z2.iter().enumerate() {
        let idx = i + 2 * m;
        if idx < out.len() {
            out[idx] = mod_add(out[idx], c, prime);
            ops.fp_add += 1;
        }
    }
    poly_trim(&mut out);
    out
}

/// Fast remainder modulo a MONIC divisor (`den.last() == Some(&1)`), charging exact field ops.
pub fn poly_rem_monic(num: &[u64], den: &[u64], prime: u64, ops: &mut OpCounter) -> Vec<u64> {
    assert!(!den.is_empty(), "division by zero polynomial");
    let d_deg = den.len() - 1;
    assert_eq!(den[d_deg], 1, "poly_rem_monic requires monic divisor");
    if num.len() <= d_deg {
        let mut r = num.to_vec();
        poly_trim(&mut r);
        return r;
    }
    if d_deg == 0 {
        return Vec::new();
    }
    let p128 = prime as u128;
    // Use u128 buffer with periodic lazy mod reduction (safe since p < 2^31 -> 16 * p^2 < 2^66 << 2^127)
    let mut rem: Vec<u128> = num.iter().map(|&c| c as u128).collect();
    let den_low: Vec<u128> = den[..d_deg].iter().map(|&c| c as u128).collect();
    let steps = num.len() - d_deg;
    for step in 0..steps {
        let hi = num.len() - 1 - step;
        let q = rem[hi] % p128;
        rem[hi] = 0;
        if q != 0 {
            let base = hi - d_deg;
            let p_minus_q = p128 - q;
            for j in 0..d_deg {
                rem[base + j] += p_minus_q * den_low[j];
            }
            ops.fp_mul += d_deg as u64;
            ops.fp_add += d_deg as u64;
        }
        if (step & 15) == 15 {
            let base = hi - d_deg;
            for slot in rem.iter_mut().take(hi).skip(base) {
                *slot %= p128;
            }
        }
    }
    let mut out: Vec<u64> = rem[..d_deg].iter().map(|&v| (v % p128) as u64).collect();
    poly_trim(&mut out);
    out
}

/// General polynomial remainder over F_p (normalizes leading coefficient of divisor when needed).
pub fn poly_rem(num: &[u64], den: &[u64], prime: u64, ops: &mut OpCounter) -> Vec<u64> {
    let mut d = den.to_vec();
    poly_trim(&mut d);
    assert!(!d.is_empty(), "poly_rem division by zero");
    let lead = *d.last().unwrap();
    if lead == 1 {
        return poly_rem_monic(num, &d, prime, ops);
    }
    let inv_lead = mod_inv(lead, prime, ops, false);
    for c in &mut d {
        *c = mod_mul(*c, inv_lead, prime);
        ops.fp_mul += 1;
    }
    poly_rem_monic(num, &d, prime, ops)
}

pub fn poly_derivative(p: &[u64], prime: u64, ops: &mut OpCounter) -> Vec<u64> {
    if p.len() <= 1 {
        return Vec::new();
    }
    let mut out = Vec::with_capacity(p.len() - 1);
    for (idx, &c) in p.iter().enumerate().skip(1) {
        out.push(mod_mul(idx as u64 % prime, c, prime));
        ops.fp_mul += 1;
    }
    poly_trim(&mut out);
    out
}

pub fn poly_gcd(a: &[u64], b: &[u64], prime: u64, ops: &mut OpCounter) -> Vec<u64> {
    let mut u = a.to_vec();
    let mut v = b.to_vec();
    poly_trim(&mut u);
    poly_trim(&mut v);
    let max_iters = u.len() + v.len() + 4;
    for _ in 0..max_iters {
        if v.is_empty() {
            break;
        }
        let r = poly_rem(&u, &v, prime, ops);
        u = v;
        v = r;
    }
    if !u.is_empty() {
        let lead = *u.last().unwrap();
        if lead != 1 {
            let inv_l = mod_inv(lead, prime, ops, false);
            for c in &mut u {
                *c = mod_mul(*c, inv_l, prime);
                ops.fp_mul += 1;
            }
        }
    }
    u
}

pub fn poly_eval_horner(poly: &[u64], x: u64, prime: u64, ops: &mut OpCounter) -> u64 {
    let mut acc = 0u64;
    let xr = x % prime;
    for &c in poly.iter().rev() {
        acc = mod_add(mod_mul(acc, xr, prime), c, prime);
        ops.fp_mul += 1;
        ops.fp_add += 1;
    }
    acc
}

pub fn product_tree(polys: Vec<Vec<u64>>, prime: u64, ops: &mut OpCounter) -> Vec<Vec<Vec<u64>>> {
    assert!(!polys.is_empty(), "nonempty product required");
    let mut tree = vec![polys];
    const MAX_TREE_LEVELS: usize = 32;
    for _ in 0..MAX_TREE_LEVELS {
        let layer = tree.last().unwrap();
        if layer.len() <= 1 {
            break;
        }
        let mut next = Vec::with_capacity(layer.len().div_ceil(2));
        let mut i = 0;
        while i < layer.len() {
            if i + 1 < layer.len() {
                next.push(poly_mul(&layer[i], &layer[i + 1], prime, ops));
            } else {
                next.push(layer[i].clone());
            }
            i += 2;
        }
        tree.push(next);
    }
    tree
}

/// Monic remainder tree multi-point evaluation; repeated coordinates are allowed.
pub fn evaluate_many(poly: &[u64], values: &[u64], prime: u64, ops: &mut OpCounter) -> Vec<u64> {
    if values.is_empty() {
        return Vec::new();
    }
    let leaves: Vec<Vec<u64>> = values
        .iter()
        .map(|&x| vec![mod_neg(x % prime, prime), 1])
        .collect();
    let tree = product_tree(leaves, prime, ops);
    let mut residues = vec![poly_rem_monic(poly, &tree.last().unwrap()[0], prime, ops)];
    for layer in tree[..tree.len() - 1].iter().rev() {
        let mut next_res = Vec::with_capacity(layer.len());
        for (i, divisor) in layer.iter().enumerate() {
            next_res.push(poly_rem_monic(&residues[i / 2], divisor, prime, ops));
        }
        residues = next_res;
    }
    residues
        .into_iter()
        .map(|rem| rem.first().copied().unwrap_or(0))
        .collect()
}

/// Quadratic Semaev pair factor `S_3(x, y, Z)` made monic OR raw cleared `F_ij(Z)`.
/// Note: in `pair_index.py`, `pair_factor` is `(x-y)^2 Z^2 - 2((x+y)(xy+a)+2b) Z + (xy-a)^2 - 4b(x+y)`.
/// Since `evaluate_many` divides `F_ij` (as numerator) by monic `(Z - x_q)` tree divisors,
/// `F_ij` needs NO leaf inversion at all (`0` inversions, `0` curve additions)!
pub fn pair_factor(
    prime: u64,
    curve_a: u64,
    curve_b: u64,
    x: u64,
    y: u64,
    ops: &mut OpCounter,
) -> Vec<u64> {
    let xr = x % prime;
    let yr = y % prime;
    assert_ne!(xr, yr, "distinct abscissae required");
    let x_plus_y = mod_add(xr, yr, prime);
    let x_minus_y = mod_sub(xr, yr, prime);
    let xy = mod_mul(xr, yr, prime);

    let xy_minus_a = mod_sub(xy, curve_a, prime);
    let c0_left = mod_mul(xy_minus_a, xy_minus_a, prime);
    let four_b = mod_mul(4 % prime, curve_b, prime);
    let c0_right = mod_mul(four_b, x_plus_y, prime);
    let c0 = mod_sub(c0_left, c0_right, prime);

    let xy_plus_a = mod_add(xy, curve_a, prime);
    let two_b = mod_mul(2 % prime, curve_b, prime);
    let inner = mod_add(mod_mul(x_plus_y, xy_plus_a, prime), two_b, prime);
    let c1 = mod_neg(mod_add(inner, inner, prime), prime);

    let c2 = mod_mul(x_minus_y, x_minus_y, prime);
    ops.fp_mul += 4;
    ops.fp_sqr += 2;
    ops.fp_add += 8;
    vec![c0, c1, c2]
}

/// Coordinate-only polynomial pair index matching `docs/known-label-pair-index-20261029/pair_index.py`.
pub struct PairIndex {
    pub prime: u64,
    pub xs: Vec<u64>,
    pub pairs: Vec<(usize, usize)>,
    pub tree: Vec<Vec<Vec<u64>>>,
}

impl PairIndex {
    pub fn new(
        prime: u64,
        curve_a: u64,
        curve_b: u64,
        abscissae: &[u64],
        ops: &mut OpCounter,
    ) -> Result<Self, &'static str> {
        if prime <= 3 || abscissae.len() < 2 {
            return Err("p>3 and at least two distinct abscissae required");
        }
        let xs: Vec<u64> = abscissae.iter().map(|&x| x % prime).collect();
        for i in 0..xs.len() {
            for j in (i + 1)..xs.len() {
                if xs[i] == xs[j] {
                    return Err("distinct abscissae required");
                }
            }
        }
        let mut pairs = Vec::with_capacity(xs.len() * (xs.len() - 1) / 2);
        let mut leaves = Vec::with_capacity(xs.len() * (xs.len() - 1) / 2);
        for i in 0..xs.len() {
            for j in (i + 1)..xs.len() {
                pairs.push((i, j));
                leaves.push(pair_factor(prime, curve_a, curve_b, xs[i], xs[j], ops));
            }
        }
        let tree = product_tree(leaves, prime, ops);
        Ok(Self {
            prime,
            xs,
            pairs,
            tree,
        })
    }

    pub fn polynomial(&self) -> &[u64] {
        &self.tree.last().unwrap()[0]
    }

    pub fn degree(&self) -> usize {
        let d = poly_degree(self.polynomial());
        assert!(d >= 0);
        d as usize
    }

    pub fn coverage_size(&self, ops: &mut OpCounter) -> Result<usize, &'static str> {
        let h = self.polynomial();
        let deg_h = poly_degree(h);
        if deg_h < 0 {
            return Ok(0);
        }
        if (deg_h as u64) >= self.prime {
            return Err("coverage shortcut requires degree < p");
        }
        let dh = poly_derivative(h, self.prime, ops);
        let g = poly_gcd(h, &dh, self.prime, ops);
        let deg_g = poly_degree(&g).max(0);
        Ok((deg_h - deg_g) as usize)
    }

    pub fn match_many(&self, abscissae: &[u64], ops: &mut OpCounter) -> Vec<Vec<(usize, usize)>> {
        let xs: Vec<u64> = abscissae.iter().map(|&x| x % self.prime).collect();
        let mut out = vec![Vec::new(); xs.len()];
        if xs.is_empty() {
            return out;
        }
        let root_vals = evaluate_many(self.polynomial(), &xs, self.prime, ops);
        let root_active: Vec<usize> = root_vals
            .into_iter()
            .enumerate()
            .filter_map(|(q, val)| if val == 0 { Some(q) } else { None })
            .collect();

        // Explicit bounded work stack instead of unbounded recursion
        let mut stack: Vec<(usize, usize, Vec<usize>)> = Vec::new();
        if !root_active.is_empty() {
            stack.push((self.tree.len() - 1, 0, root_active));
        }
        let max_visits = self.pairs.len().saturating_mul(4).saturating_add(16);
        for _ in 0..max_visits {
            let Some((level, node, active)) = stack.pop() else {
                break;
            };
            if active.is_empty() {
                continue;
            }
            if level == 0 {
                let pair = self.pairs[node];
                for q in active {
                    out[q].push(pair);
                    ops.table_ops += 1;
                }
                continue;
            }
            // Push right child then left child so left child is visited first (sorted order)
            for &child in &[2 * node + 1, 2 * node] {
                if child >= self.tree[level - 1].len() {
                    continue;
                }
                let child_xs: Vec<u64> = active.iter().map(|&q| xs[q]).collect();
                let vals = evaluate_many(&self.tree[level - 1][child], &child_xs, self.prime, ops);
                let sub_active: Vec<usize> = active
                    .iter()
                    .copied()
                    .zip(vals)
                    .filter_map(|(q, v)| if v == 0 { Some(q) } else { None })
                    .collect();
                if !sub_active.is_empty() {
                    stack.push((level - 1, child, sub_active));
                }
            }
        }
        out
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct SignedEdge {
    pub i: usize,
    pub j: usize,
    pub sign: i8,
    pub label: (u64, u64),
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct IdentityTarget {
    pub query: usize,
    pub label: (u64, u64),
    pub candidate_d: Option<u64>,
}

pub struct WitnessBatchResult {
    pub edges: Vec<SignedEdge>,
    pub identity_targets: Vec<IdentityTarget>,
    pub witness_group_additions: u64,
}

/// Localize and independently check `R_i + sign * R_j = target_sign * T_q` (`pair_index.py::signed_witnesses`).
pub fn signed_witnesses(
    index: &PairIndex,
    curve: &CurveFp,
    vertices: &[AffinePoint],
    targets: &[AffinePoint],
    labels: &[(u64, u64)],
    pair_cache: &mut Vec<Option<(AffinePoint, AffinePoint)>>,
    ops: &mut OpCounter,
) -> Result<WitnessBatchResult, &'static str> {
    if vertices.len() != index.xs.len() || targets.len() != labels.len() {
        return Err("point/label dimensions differ");
    }
    for (pt, &x_idx) in vertices.iter().zip(index.xs.iter()) {
        match *pt {
            AffinePoint::Infinity => return Err("vertices do not match indexed abscissae"),
            AffinePoint::Finite(px, _) => {
                if px % index.prime != x_idx {
                    return Err("vertices do not match indexed abscissae");
                }
            }
        }
    }
    let n = vertices.len();
    if pair_cache.len() < n * n {
        pair_cache.resize(n * n, None);
    }

    let mut finite_queries = Vec::with_capacity(targets.len());
    let mut finite_xs = Vec::with_capacity(targets.len());
    let mut identity_targets = Vec::new();
    let r = curve.r;

    for (q, &target) in targets.iter().enumerate() {
        match target {
            AffinePoint::Infinity => {
                let a = labels[q].0 % r;
                let b = labels[q].1 % r;
                let cand = if b != 0 {
                    let inv_b = mod_inv(b, r, ops, true);
                    ops.fr_mul += 1;
                    Some(mod_mul(mod_neg(a, r), inv_b, r))
                } else {
                    None
                };
                identity_targets.push(IdentityTarget {
                    query: q,
                    label: (a, b),
                    candidate_d: cand,
                });
            }
            AffinePoint::Finite(tx, _) => {
                finite_queries.push(q);
                finite_xs.push(tx);
            }
        }
    }

    let matches = index.match_many(&finite_xs, ops);
    let mut edges = Vec::new();
    let mut witness_group_additions = 0u64;

    for (q, pairs) in finite_queries.into_iter().zip(matches) {
        let t_pt = targets[q];
        let neg_t_pt = curve.neg(t_pt);
        for (i, j) in pairs {
            let cache_idx = i * n + j;
            let (plus_pt, minus_pt) = if let Some(cached) = pair_cache[cache_idx] {
                ops.table_ops += 1;
                cached
            } else {
                let p_sum = curve.add(vertices[i], vertices[j], ops);
                let p_diff = curve.add(vertices[i], curve.neg(vertices[j]), ops);
                witness_group_additions += 2;
                pair_cache[cache_idx] = Some((p_sum, p_diff));
                ops.table_ops += 1;
                (p_sum, p_diff)
            };

            let mut found = Vec::with_capacity(1);
            for (sign, res_pt) in [(1i8, plus_pt), (-1i8, minus_pt)] {
                for (t_sign, cmp_pt) in [(1i8, t_pt), (-1i8, neg_t_pt)] {
                    if res_pt == cmp_pt {
                        let la = if t_sign == 1 {
                            labels[q].0 % r
                        } else {
                            mod_neg(labels[q].0 % r, r)
                        };
                        let lb = if t_sign == 1 {
                            labels[q].1 % r
                        } else {
                            mod_neg(labels[q].1 % r, r)
                        };
                        ops.fr_add += 2;
                        found.push(SignedEdge {
                            i,
                            j,
                            sign,
                            label: (la, lb),
                        });
                    }
                }
            }
            if found.len() != 1 {
                return Err("pair polynomial failed actual point verification");
            }
            edges.push(found[0]);
        }
    }

    Ok(WitnessBatchResult {
        edges,
        identity_targets,
        witness_group_additions,
    })
}
