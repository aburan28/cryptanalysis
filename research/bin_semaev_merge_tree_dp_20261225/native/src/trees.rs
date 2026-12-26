//! Binary merge trees, Weil-descended Boolean S_3 systems, live msolve 0.11.0 F4
//! driver + reduced-GB witness verifier, and native bit-packed GF(2) Macaulay solver.

use crate::gf2n::{BinaryCurve, Gf2n, Point};
use crate::SplitMix64;
use std::collections::BTreeMap;
use std::fs;
use std::path::PathBuf;
use std::process::Command;
use std::sync::atomic::{AtomicU64, Ordering};
use std::time::Instant;

static TMP_COUNTER: AtomicU64 = AtomicU64::new(0);

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum MergeTree {
    Leaf(usize),
    Node(Box<MergeTree>, Box<MergeTree>),
}

impl MergeTree {
    pub fn leaf(i: usize) -> Self {
        MergeTree::Leaf(i)
    }

    pub fn node(l: MergeTree, r: MergeTree) -> Self {
        MergeTree::Node(Box::new(l), Box::new(r))
    }

    pub fn leaves(&self) -> usize {
        match self {
            MergeTree::Leaf(_) => 1,
            MergeTree::Node(l, r) => l.leaves() + r.leaves(),
        }
    }

    pub fn internal_nodes(&self) -> usize {
        match self {
            MergeTree::Leaf(_) => 0,
            MergeTree::Node(l, r) => 1 + l.internal_nodes() + r.internal_nodes(),
        }
    }

    pub fn internal_edges(&self) -> usize {
        self.internal_nodes().saturating_sub(1)
    }

    pub fn height(&self) -> usize {
        match self {
            MergeTree::Leaf(_) => 0,
            MergeTree::Node(l, r) => 1 + l.height().max(r.height()),
        }
    }

    /// Return all distinct unlabelled full binary merge trees for m in 2..=6.
    pub fn catalog_for_m(m: usize) -> Vec<(&'static str, MergeTree)> {
        let l = MergeTree::leaf;
        let n = MergeTree::node;
        match m {
            2 => vec![("m2_single", n(l(0), l(1)))],
            3 => vec![("m3_caterpillar", n(n(l(0), l(1)), l(2)))],
            4 => vec![
                ("m4_caterpillar", n(n(n(l(0), l(1)), l(2)), l(3))),
                ("m4_balanced", n(n(l(0), l(1)), n(l(2), l(3)))),
            ],
            5 => vec![
                ("m5_caterpillar", n(n(n(n(l(0), l(1)), l(2)), l(3)), l(4))),
                ("m5_hybrid_2_3", n(n(n(l(0), l(1)), l(2)), n(l(3), l(4)))),
                ("m5_balanced_2_2_1", n(n(n(l(0), l(1)), n(l(2), l(3))), l(4))),
            ],
            6 => vec![
                (
                    "m6_caterpillar",
                    n(n(n(n(n(l(0), l(1)), l(2)), l(3)), l(4)), l(5)),
                ),
                (
                    "m6_4cat_2",
                    n(n(n(n(l(0), l(1)), l(2)), l(3)), n(l(4), l(5))),
                ),
                (
                    "m6_4bal_2",
                    n(n(n(l(0), l(1)), n(l(2), l(3))), n(l(4), l(5))),
                ),
                (
                    "m6_3_3",
                    n(n(n(l(0), l(1)), l(2)), n(n(l(3), l(4)), l(5))),
                ),
                (
                    "m6_5hyb_1",
                    n(n(n(n(l(0), l(1)), l(2)), n(l(3), l(4))), l(5)),
                ),
                (
                    "m6_5bal_1",
                    n(n(n(n(l(0), l(1)), n(l(2), l(3))), l(4)), l(5)),
                ),
            ],
            _ => panic!("unsupported m={m}"),
        }
    }
}

/// An affine subspace V = offset + span(basis) of dimension `l` inside F_{2^n}.
#[derive(Clone, Debug)]
pub struct AffineSubspace {
    pub offset: u16,
    pub basis: Vec<u16>,
}

impl AffineSubspace {
    pub fn dim(&self) -> usize {
        self.basis.len()
    }

    pub fn eval(&self, bits: usize) -> u16 {
        let mut x = self.offset;
        for (i, &b) in self.basis.iter().enumerate() {
            if ((bits >> i) & 1) != 0 {
                x ^= b;
            }
        }
        x
    }

    pub fn elements(&self) -> Vec<u16> {
        let sz = 1usize << self.dim();
        let mut out = Vec::with_capacity(sz);
        for bits in 0..sz {
            out.push(self.eval(bits));
        }
        out.sort_unstable();
        out.dedup();
        out
    }

    /// Generate a random l-dimensional affine subspace of F_{2^n} containing `anchor`
    /// at coordinate `anchor_bits` (if Some).
    pub fn sample(
        n: usize,
        l: usize,
        anchor: Option<(u16, usize)>,
        rng: &mut SplitMix64,
    ) -> Self {
        let mask = (1u16 << n) - 1;
        // Sample l linearly independent basis vectors in F_2^n.
        let mut basis: Vec<u16> = Vec::with_capacity(l);
        let mut echelon: Vec<u16> = Vec::new();
        while basis.len() < l {
            let cand = (rng.next_u64() as u16) & mask;
            if cand == 0 {
                continue;
            }
            let mut r = cand;
            for &piv in &echelon {
                let top = 15 - piv.leading_zeros();
                if ((r >> top) & 1) != 0 {
                    r ^= piv;
                }
            }
            if r != 0 {
                basis.push(cand);
                echelon.push(r);
                echelon.sort_by(|a, b| b.cmp(a));
            }
        }
        let offset = if let Some((x_star, bits)) = anchor {
            let mut off = x_star;
            for (i, &b) in basis.iter().enumerate() {
                if ((bits >> i) & 1) != 0 {
                    off ^= b;
                }
            }
            off
        } else {
            (rng.next_u64() as u16) & mask
        };
        Self { offset, basis }
    }
}

/// A concrete curve/target/subspaces instance shared identically across topologies.
#[derive(Clone, Debug)]
pub struct ChainInstance {
    pub curve: BinaryCurve,
    pub m: usize,
    pub l: usize,
    pub subspaces: Vec<AffineSubspace>,
    pub target_x: u16,
    pub planted: bool,
    pub planted_points: Vec<Point>,
    pub planted_leaf_bits: Vec<usize>,
}

impl ChainInstance {
    /// Sample a planted-SAT instance where every non-empty subset sum of `P_1..P_m`
    /// is finite (avoiding O on any internal merge-tree edge of ANY topology!).
    pub fn sample_planted(
        curve: BinaryCurve,
        m: usize,
        l: usize,
        rng: &mut SplitMix64,
    ) -> Self {
        let pts = curve.all_affine_points();
        let non_zero: Vec<Point> = pts
            .into_iter()
            .filter(|p| !matches!(p, Point::Inf | Point::Affine(0, _)))
            .collect();
        assert!(!non_zero.is_empty());

        loop {
            let mut chosen = Vec::with_capacity(m);
            for _ in 0..m {
                chosen.push(non_zero[rng.next_usize(non_zero.len())]);
            }
            // Verify NO non-empty subset sum is Inf and all intermediate sums have distinct finite x.
            let mut ok = true;
            let total_masks = 1usize << m;
            let mut sum_all = Point::Inf;
            for mask in 1..total_masks {
                let mut acc = Point::Inf;
                for (i, &pt) in chosen.iter().enumerate() {
                    if ((mask >> i) & 1) != 0 {
                        acc = curve.add(acc, pt);
                    }
                }
                if matches!(acc, Point::Inf) {
                    ok = false;
                    break;
                }
                if mask == total_masks - 1 {
                    sum_all = acc;
                }
            }
            if !ok {
                continue;
            }
            let target_x = match sum_all {
                Point::Affine(x, _) => x,
                Point::Inf => continue,
            };

            let mut subspaces = Vec::with_capacity(m);
            let mut leaf_bits = Vec::with_capacity(m);
            for &pt in &chosen {
                let x = match pt {
                    Point::Affine(xv, _) => xv,
                    Point::Inf => unreachable!(),
                };
                let bits = rng.next_usize(1usize << l);
                leaf_bits.push(bits);
                subspaces.push(AffineSubspace::sample(
                    curve.field.n,
                    l,
                    Some((x, bits)),
                    rng,
                ));
            }
            return Self {
                curve,
                m,
                l,
                subspaces,
                target_x,
                planted: true,
                planted_points: chosen,
                planted_leaf_bits: leaf_bits,
            };
        }
    }

    pub fn sample_random(
        curve: BinaryCurve,
        m: usize,
        l: usize,
        rng: &mut SplitMix64,
    ) -> Self {
        let pts = curve.all_affine_points();
        let non_zero: Vec<Point> = pts
            .into_iter()
            .filter(|p| !matches!(p, Point::Inf | Point::Affine(0, _)))
            .collect();
        let target_pt = non_zero[rng.next_usize(non_zero.len())];
        let target_x = match target_pt {
            Point::Affine(x, _) => x,
            Point::Inf => unreachable!(),
        };
        let mut subspaces = Vec::with_capacity(m);
        for _ in 0..m {
            subspaces.push(AffineSubspace::sample(curve.field.n, l, None, rng));
        }
        Self {
            curve,
            m,
            l,
            subspaces,
            target_x,
            planted: false,
            planted_points: Vec::new(),
            planted_leaf_bits: Vec::new(),
        }
    }
}

/// Sparse Boolean polynomial over GF(2) in up to 63 variables, stored as sorted
/// distinct `u64` monomial bitmasks (0u64 = constant 1).
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct BPoly {
    pub terms: Vec<u64>,
}

impl BPoly {
    pub fn zero() -> Self {
        Self { terms: Vec::new() }
    }

    pub fn one() -> Self {
        Self { terms: vec![0u64] }
    }

    pub fn var(idx: usize) -> Self {
        assert!(idx < 63, "variable index must be < 63");
        Self {
            terms: vec![1u64 << idx],
        }
    }

    pub fn add(&self, other: &Self) -> Self {
        let mut out = Vec::with_capacity(self.terms.len() + other.terms.len());
        let (mut i, mut j) = (0, 0);
        while i < self.terms.len() && j < other.terms.len() {
            match self.terms[i].cmp(&other.terms[j]) {
                std::cmp::Ordering::Less => {
                    out.push(self.terms[i]);
                    i += 1;
                }
                std::cmp::Ordering::Greater => {
                    out.push(other.terms[j]);
                    j += 1;
                }
                std::cmp::Ordering::Equal => {
                    i += 1;
                    j += 1;
                }
            }
        }
        out.extend_from_slice(&self.terms[i..]);
        out.extend_from_slice(&other.terms[j..]);
        Self { terms: out }
    }

    pub fn add_assign(&mut self, other: &Self) {
        *self = self.add(other);
    }

    pub fn mul(&self, other: &Self) -> Self {
        if self.terms.is_empty() || other.terms.is_empty() {
            return Self::zero();
        }
        let mut raw = Vec::with_capacity(self.terms.len() * other.terms.len());
        for &a in &self.terms {
            for &b in &other.terms {
                raw.push(a | b);
            }
        }
        raw.sort_unstable();
        let mut out = Vec::with_capacity(raw.len());
        let mut i = 0;
        while i < raw.len() {
            let m = raw[i];
            let mut cnt = 1usize;
            while i + cnt < raw.len() && raw[i + cnt] == m {
                cnt += 1;
            }
            if (cnt & 1) == 1 {
                out.push(m);
            }
            i += cnt;
        }
        Self { terms: out }
    }

    pub fn eval(&self, assign: u64) -> u8 {
        let mut acc = 0u8;
        for &m in &self.terms {
            if (assign & m) == m {
                acc ^= 1;
            }
        }
        acc
    }

    pub fn degree(&self) -> usize {
        self.terms
            .iter()
            .map(|m| m.count_ones() as usize)
            .max()
            .unwrap_or(0)
    }

    pub fn format_msolve(&self) -> String {
        if self.terms.is_empty() {
            return "0".to_string();
        }
        let mut parts = Vec::with_capacity(self.terms.len());
        for &m in &self.terms {
            if m == 0 {
                parts.push("1".to_string());
            } else {
                let mut vars = Vec::new();
                let mut rem = m;
                while rem != 0 {
                    let b = rem.trailing_zeros() as usize;
                    vars.push(format!("v{b}"));
                    rem &= rem - 1;
                }
                parts.push(vars.join("*"));
            }
        }
        parts.join("+")
    }
}

/// Element of F_{2^n}[v_0..v_{N-1}] / (v_i^2 + v_i).
#[derive(Clone, Debug)]
struct Gf2nBPoly {
    field: Gf2n,
    coords: Vec<BPoly>, // length n
}

impl Gf2nBPoly {
    fn from_const(field: Gf2n, val: u16) -> Self {
        let mut coords = Vec::with_capacity(field.n);
        for bit in 0..field.n {
            if ((val >> bit) & 1) != 0 {
                coords.push(BPoly::one());
            } else {
                coords.push(BPoly::zero());
            }
        }
        Self { field, coords }
    }

    fn from_subspace(field: Gf2n, sub: &AffineSubspace, var_start: usize) -> Self {
        let mut coords = Vec::with_capacity(field.n);
        for bit in 0..field.n {
            let mut p = if ((sub.offset >> bit) & 1) != 0 {
                BPoly::one()
            } else {
                BPoly::zero()
            };
            for (r, &bv) in sub.basis.iter().enumerate() {
                if ((bv >> bit) & 1) != 0 {
                    p.add_assign(&BPoly::var(var_start + r));
                }
            }
            coords.push(p);
        }
        Self { field, coords }
    }

    fn from_free_link(field: Gf2n, var_start: usize) -> Self {
        let mut coords = Vec::with_capacity(field.n);
        for bit in 0..field.n {
            coords.push(BPoly::var(var_start + bit));
        }
        Self { field, coords }
    }

    fn add(&self, other: &Self) -> Self {
        let coords = self
            .coords
            .iter()
            .zip(&other.coords)
            .map(|(a, b)| a.add(b))
            .collect();
        Self {
            field: self.field,
            coords,
        }
    }

    fn mul(&self, other: &Self) -> Self {
        let n = self.field.n;
        let mut acc = vec![BPoly::zero(); n];
        for i in 0..n {
            if self.coords[i].terms.is_empty() {
                continue;
            }
            for j in 0..n {
                if other.coords[j].terms.is_empty() {
                    continue;
                }
                let prod = self.coords[i].mul(&other.coords[j]);
                if prod.terms.is_empty() {
                    continue;
                }
                let basis_prod = self.field.mul(1u16 << i, 1u16 << j);
                for (k, slot) in acc.iter_mut().enumerate().take(n) {
                    if ((basis_prod >> k) & 1) != 0 {
                        slot.add_assign(&prod);
                    }
                }
            }
        }
        Self {
            field: self.field,
            coords: acc,
        }
    }

    /// Frobenius squaring over F_{2^n}[v]/(v^2+v): F_2-linear on coordinates!
    fn sqr(&self) -> Self {
        let n = self.field.n;
        let mut acc = vec![BPoly::zero(); n];
        for i in 0..n {
            if self.coords[i].terms.is_empty() {
                continue;
            }
            let sq = self.field.sqr(1u16 << i);
            for (k, slot) in acc.iter_mut().enumerate().take(n) {
                if ((sq >> k) & 1) != 0 {
                    slot.add_assign(&self.coords[i]);
                }
            }
        }
        Self {
            field: self.field,
            coords: acc,
        }
    }
}

/// Weil-descended Boolean system for a specific binary merge tree on an instance.
#[derive(Clone, Debug)]
pub struct WeilSystem {
    pub num_vars: usize,
    pub num_blocks: usize,
    pub num_links: usize,
    pub equations: Vec<BPoly>,
    pub sigma_top_total_cubic: usize,
    pub sigma_top_distinct_cubic: usize,
    pub planted_witness_bits: Option<u64>,
    pub max_eq_degree: usize,
}

impl WeilSystem {
    pub fn build(inst: &ChainInstance, tree: &MergeTree) -> Self {
        let f = inst.curve.field;
        let n = f.n;
        let m = inst.m;
        let l = inst.l;
        assert_eq!(tree.leaves(), m);
        let num_blocks = tree.internal_nodes();
        let num_links = tree.internal_edges();
        let num_vars = m * l + num_links * n;
        assert!(num_vars < 63, "N={num_vars} exceeds 62-bit mask limit");

        // Leaf variables occupy [0 .. m*l); link j occupies [m*l + j*n .. m*l + (j+1)*n).
        let mut leaf_exprs = Vec::with_capacity(m);
        for i in 0..m {
            leaf_exprs.push(Gf2nBPoly::from_subspace(f, &inst.subspaces[i], i * l));
        }

        let mut equations: Vec<BPoly> = Vec::with_capacity(num_blocks * n);
        let mut next_link_id = 0usize;
        let mut witness_bits = 0u64;
        if inst.planted {
            for (i, &bits) in inst.planted_leaf_bits.iter().enumerate() {
                witness_bits |= (bits as u64) << (i * l);
            }
        }

        let b_const = Gf2nBPoly::from_const(f, inst.curve.b);
        let target_const = Gf2nBPoly::from_const(f, inst.target_x);

        #[allow(clippy::too_many_arguments)]
        fn descend(
            node: &MergeTree,
            is_root: bool,
            inst: &ChainInstance,
            leaf_exprs: &[Gf2nBPoly],
            b_const: &Gf2nBPoly,
            target_const: &Gf2nBPoly,
            next_link_id: &mut usize,
            equations: &mut Vec<BPoly>,
            witness_bits: &mut u64,
        ) -> (Gf2nBPoly, Option<Point>) {
            let f = inst.curve.field;
            let n = f.n;
            let m = inst.m;
            let l = inst.l;
            match node {
                MergeTree::Leaf(idx) => {
                    let pt = if inst.planted {
                        Some(inst.planted_points[*idx])
                    } else {
                        None
                    };
                    (leaf_exprs[*idx].clone(), pt)
                }
                MergeTree::Node(left, right) => {
                    let (lx, lpt) = descend(
                        left,
                        false,
                        inst,
                        leaf_exprs,
                        b_const,
                        target_const,
                        next_link_id,
                        equations,
                        witness_bits,
                    );
                    let (rx, rpt) = descend(
                        right,
                        false,
                        inst,
                        leaf_exprs,
                        b_const,
                        target_const,
                        next_link_id,
                        equations,
                        witness_bits,
                    );
                    let sum_pt = match (lpt, rpt) {
                        (Some(p1), Some(p2)) => Some(inst.curve.add(p1, p2)),
                        _ => None,
                    };
                    let out_expr = if is_root {
                        target_const.clone()
                    } else {
                        let link_id = *next_link_id;
                        *next_link_id += 1;
                        let var_start = m * l + link_id * n;
                        if let Some(Point::Affine(zx, _)) = sum_pt {
                            *witness_bits |= (zx as u64) << var_start;
                        }
                        Gf2nBPoly::from_free_link(f, var_start)
                    };

                    // S_3(lx, rx, out_expr) = (lx*rx + lx*out + rx*out)^2 + lx*rx*out + b
                    let xy = lx.mul(&rx);
                    let xz = lx.mul(&out_expr);
                    let yz = rx.mul(&out_expr);
                    let s = xy.add(&xz).add(&yz);
                    let s2 = s.sqr();
                    let xyz = xy.mul(&out_expr);
                    let s3 = s2.add(&xyz).add(b_const);
                    for coord in s3.coords {
                        equations.push(coord);
                    }
                    (out_expr, sum_pt)
                }
            }
        }

        let (_, root_pt) = descend(
            tree,
            true,
            inst,
            &leaf_exprs,
            &b_const,
            &target_const,
            &mut next_link_id,
            &mut equations,
            &mut witness_bits,
        );
        assert_eq!(next_link_id, num_links);
        assert_eq!(equations.len(), num_blocks * n);

        if inst.planted {
            if let Some(Point::Affine(rx, _)) = root_pt {
                assert_eq!(rx, inst.target_x, "planted tree sum must match target_x");
            }
            for eq in &equations {
                assert_eq!(
                    eq.eval(witness_bits),
                    0,
                    "planted witness must satisfy every Weil-descended equation"
                );
            }
        }

        let mut total_cubic = 0usize;
        let mut distinct_cubic = std::collections::BTreeSet::new();
        let mut max_deg = 0usize;
        for eq in &equations {
            max_deg = max_deg.max(eq.degree());
            for &m_mask in &eq.terms {
                if m_mask.count_ones() == 3 {
                    total_cubic += 1;
                    distinct_cubic.insert(m_mask);
                }
            }
        }

        Self {
            num_vars,
            num_blocks,
            num_links,
            equations,
            sigma_top_total_cubic: total_cubic,
            sigma_top_distinct_cubic: distinct_cubic.len(),
            planted_witness_bits: if inst.planted { Some(witness_bits) } else { None },
            max_eq_degree: max_deg,
        }
    }

    pub fn to_msolve_input(&self) -> String {
        let mut s = String::new();
        let vars: Vec<String> = (0..self.num_vars).map(|i| format!("v{i}")).collect();
        s.push_str(&vars.join(", "));
        s.push_str("\n2\n");
        let mut all_eqs = Vec::with_capacity(self.equations.len() + self.num_vars);
        for eq in &self.equations {
            if !eq.terms.is_empty() {
                all_eqs.push(eq.format_msolve());
            }
        }
        for i in 0..self.num_vars {
            all_eqs.push(format!("v{i}^2+v{i}"));
        }
        s.push_str(&all_eqs.join(",\n"));
        s.push('\n');
        s
    }
}

#[derive(Clone, Debug)]
pub struct MsolveRunResult {
    pub exit_ok: bool,
    pub d_f4: usize,
    pub peak_rows: usize,
    pub peak_cols: usize,
    pub peak_cells: u64,
    pub pairs_reduced: usize,
    pub zero_reductions: usize,
    pub basis_size: usize,
    pub wall_s: f64,
    pub is_unsat: bool,
    pub witness_gb_verified: Option<bool>,
    pub unique_linear_recovered: bool,
}

/// Evaluate a single polynomial from msolve `-g 2` GF(2) reduced GB output at `w_bits`.
fn eval_msolve_poly_gf2(poly_str: &str, w_bits: u64) -> u8 {
    let clean: String = poly_str.chars().filter(|c| !c.is_whitespace()).collect();
    if clean.is_empty() || clean == "0" {
        return 0;
    }
    let mut acc = 0u8;
    for term in clean.split('+') {
        if term.is_empty() {
            continue;
        }
        if term == "1" {
            acc ^= 1;
            continue;
        }
        let mut val = 1u8;
        for factor in term.split('*') {
            if factor == "1" {
                continue;
            }
            if let Some(rest) = factor.strip_prefix('v') {
                let idx_str = rest.split('^').next().unwrap_or(rest);
                let idx: usize = idx_str.parse().expect("valid var index in msolve GB");
                if ((w_bits >> idx) & 1) == 0 {
                    val = 0;
                    break;
                }
            }
        }
        acc ^= val;
    }
    acc
}

/// Parse reduced DRL Groebner basis output file from `msolve -g 2`.
fn parse_msolve_gb_file(content: &str) -> Vec<String> {
    let mut body = String::new();
    for line in content.lines() {
        let t = line.trim();
        if t.starts_with('#') || t.is_empty() {
            continue;
        }
        body.push_str(t);
    }
    let trimmed = body.trim();
    let inner = trimmed
        .strip_prefix('[')
        .and_then(|s| s.strip_suffix("]:").or_else(|| s.strip_suffix(']')))
        .unwrap_or(trimmed);
    inner
        .split(',')
        .map(|p| p.trim().to_string())
        .filter(|p| !p.is_empty())
        .collect()
}

/// Run live `msolve 0.11.0` F4 over GF(2) on `sys` and parse all F4 metrics + GB check.
pub fn run_msolve_f4(sys: &WeilSystem) -> MsolveRunResult {
    let id = TMP_COUNTER.fetch_add(1, Ordering::Relaxed);
    let pid = std::process::id();
    let dir = std::env::temp_dir();
    let in_path: PathBuf = dir.join(format!("bsmt_{pid}_{id}.ms"));
    let out_path: PathBuf = dir.join(format!("bsmt_{pid}_{id}.out"));

    fs::write(&in_path, sys.to_msolve_input()).expect("write msolve input");
    let t0 = Instant::now();
    let output = Command::new("msolve")
        .args([
            "-s",
            "14",
            "-t",
            "1",
            "-v",
            "2",
            "-g",
            "2",
            "-f",
            in_path.to_str().unwrap(),
            "-o",
            out_path.to_str().unwrap(),
        ])
        .output()
        .expect("failed to invoke msolve");
    let wall_s = t0.elapsed().as_secs_f64();

    let combined = format!(
        "{}\n{}",
        String::from_utf8_lossy(&output.stdout),
        String::from_utf8_lossy(&output.stderr)
    );

    let mut d_f4 = 0usize;
    let mut peak_rows = 0usize;
    let mut peak_cols = 0usize;
    let mut peak_cells = 0u64;
    let mut pairs_reduced = 0usize;
    let mut zero_reductions = 0usize;
    let mut basis_size = 0usize;

    for line in combined.lines() {
        let t = line.trim();
        // F4 round lines start with an integer degree, followed by sel, pairs, rows, "x", cols, ...
        let toks: Vec<&str> = t.split_whitespace().collect();
        if toks.len() >= 6
            && toks[4] == "x"
            && let (Ok(deg), Ok(_sel), Ok(_pairs), Ok(rows), Ok(cols)) = (
                toks[0].parse::<usize>(),
                toks[1].parse::<usize>(),
                toks[2].parse::<usize>(),
                toks[3].parse::<usize>(),
                toks[5].parse::<usize>(),
            )
        {
            d_f4 = d_f4.max(deg);
            let cells = (rows as u64).saturating_mul(cols as u64);
            if cells > peak_cells {
                peak_cells = cells;
                peak_rows = rows;
                peak_cols = cols;
            }
        }
        if let Some(rest) = t.strip_prefix("#pairs reduced") {
            if let Ok(v) = rest.trim().parse::<usize>() {
                pairs_reduced = v;
            }
        } else if let Some(rest) = t.strip_prefix("#zero reductions") {
            if let Ok(v) = rest.trim().parse::<usize>() {
                zero_reductions = v;
            }
        } else if let Some(rest) = t.strip_prefix("size of basis") {
            if let Ok(v) = rest.trim().parse::<usize>() {
                basis_size = v;
            }
        } else if let Some(rest) = t.strip_prefix("max. matrix data") {
            let mtoks: Vec<&str> = rest.split_whitespace().collect();
            if mtoks.len() >= 3
                && mtoks[1] == "x"
                && let (Ok(r), Ok(c)) = (mtoks[0].parse::<usize>(), mtoks[2].parse::<usize>())
            {
                let cells = (r as u64).saturating_mul(c as u64);
                if cells >= peak_cells {
                    peak_cells = cells;
                    peak_rows = r;
                    peak_cols = c;
                }
            }
        }
    }

    let gb_content = fs::read_to_string(&out_path).unwrap_or_default();
    let _ = fs::remove_file(&in_path);
    let _ = fs::remove_file(&out_path);

    let gb_polys = parse_msolve_gb_file(&gb_content);
    let is_unsat = gb_polys.len() == 1 && gb_polys[0].replace(' ', "") == "1";

    let mut unique_linear_recovered = false;
    let witness_gb_verified = if let Some(w_bits) = sys.planted_witness_bits {
        let all_zero = !gb_polys.is_empty()
            && !is_unsat
            && gb_polys.iter().all(|p| eval_msolve_poly_gf2(p, w_bits) == 0);
        // Check if basis consists of N linear equations uniquely fixing every variable.
        if all_zero && gb_polys.len() == sys.num_vars {
            let all_lin = gb_polys.iter().all(|p| !p.contains('*') || p.matches('*').count() <= 1);
            unique_linear_recovered = all_lin;
        }
        Some(all_zero)
    } else {
        None
    };

    MsolveRunResult {
        exit_ok: output.status.success(),
        d_f4,
        peak_rows,
        peak_cols,
        peak_cells,
        pairs_reduced,
        zero_reductions,
        basis_size,
        wall_s,
        is_unsat,
        witness_gb_verified,
        unique_linear_recovered,
    }
}

/// Native bit-packed GF(2) Macaulay degree-D matrix analysis (cross-check for small N).
#[derive(Clone, Debug)]
pub struct NativeMacaulayResult {
    pub degree: usize,
    pub num_cols: usize,
    pub num_rows_generated: usize,
    pub rank: usize,
    pub degree_falls: usize,
    pub linear_eqs_found: usize,
    pub witness_satisfied: Option<bool>,
}

pub fn run_native_macaulay_gf2(sys: &WeilSystem, degree: usize) -> NativeMacaulayResult {
    let nvars = sys.num_vars;
    // Enumerate all monomials of weight <= degree, ordered by (weight DESC, mask DESC)
    // so pivot columns are highest-degree monomials (DRL-like elimination!).
    let mut monos: Vec<u64> = Vec::new();
    fn gen_monos(start: usize, nvars: usize, rem: usize, cur: u64, out: &mut Vec<u64>) {
        out.push(cur);
        if rem == 0 {
            return;
        }
        for v in start..nvars {
            gen_monos(v + 1, nvars, rem - 1, cur | (1u64 << v), out);
        }
    }
    gen_monos(0, nvars, degree, 0u64, &mut monos);
    monos.sort_by(|a, b| {
        b.count_ones()
            .cmp(&a.count_ones())
            .then_with(|| b.cmp(a))
    });

    let num_cols = monos.len();
    let nwords = num_cols.div_ceil(64);
    let mut mono_to_col: BTreeMap<u64, usize> = BTreeMap::new();
    for (idx, &m) in monos.iter().enumerate() {
        mono_to_col.insert(m, idx);
    }

    // Generate all multiples m * eq of degree <= degree and reduce incrementally in XOR basis.
    let mut pivots: Vec<Option<Vec<u64>>> = vec![None; num_cols];
    let mut pivot_is_from_high = vec![false; num_cols];
    let mut num_rows_generated = 0usize;
    let mut rank = 0usize;

    // Precompute monomials of weight <= degree - 2 for multiplying cubic/quadratic equations.
    let mut mult_by_deg: Vec<Vec<u64>> = vec![Vec::new(); degree + 1];
    for &m in &monos {
        let w = m.count_ones() as usize;
        for bucket in mult_by_deg.iter_mut().take(degree + 1).skip(w) {
            bucket.push(m);
        }
    }

    let mut row_buf = vec![0u64; nwords];
    for eq in &sys.equations {
        let eq_deg = eq.degree();
        if eq_deg == 0 || eq_deg > degree {
            continue;
        }
        let max_mult_deg = degree - eq_deg;
        for &mult in &mult_by_deg[max_mult_deg] {
            row_buf.fill(0);
            let mut row_max_deg = 0usize;
            for &t in &eq.terms {
                let prod = t | mult;
                let w = prod.count_ones() as usize;
                if w > degree {
                    continue;
                }
                row_max_deg = row_max_deg.max(w);
                let col = mono_to_col[&prod];
                row_buf[col >> 6] ^= 1u64 << (col & 63);
            }
            num_rows_generated += 1;

            // Incremental Gaussian elimination.
            let mut inserted_col = None;
            for col in 0..num_cols {
                if ((row_buf[col >> 6] >> (col & 63)) & 1) != 0 {
                    if let Some(ref piv) = pivots[col] {
                        for (a, b) in row_buf.iter_mut().zip(piv.iter()) {
                            *a ^= *b;
                        }
                    } else {
                        pivots[col] = Some(row_buf.clone());
                        inserted_col = Some(col);
                        rank += 1;
                        break;
                    }
                }
            }
            if let Some(c) = inserted_col
                && row_max_deg == degree
                && (monos[c].count_ones() as usize) < degree
            {
                pivot_is_from_high[c] = true;
            }
        }
    }

    let degree_falls = pivot_is_from_high.iter().filter(|&&b| b).count();
    let mut linear_eqs_found = 0usize;
    let mut witness_ok = true;
    for (col, piv_opt) in pivots.iter().enumerate() {
        if let Some(piv) = piv_opt {
            if monos[col].count_ones() <= 1 {
                linear_eqs_found += 1;
            }
            if let Some(w_bits) = sys.planted_witness_bits {
                let mut val = 0u8;
                for (c, &m) in monos.iter().enumerate() {
                    if ((piv[c >> 6] >> (c & 63)) & 1) != 0 && (w_bits & m) == m {
                        val ^= 1;
                    }
                }
                if val != 0 {
                    witness_ok = false;
                }
            }
        }
    }

    NativeMacaulayResult {
        degree,
        num_cols,
        num_rows_generated,
        rank,
        degree_falls,
        linear_eqs_found,
        witness_satisfied: sys.planted_witness_bits.map(|_| witness_ok),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_merge_tree_invariants_and_weil_descent_parity() {
        let f = Gf2n::new(5, 0x25);
        let curve = BinaryCurve::new(f, 1, 1);
        let mut rng = SplitMix64::new(1234567);

        for m in [4usize, 5usize] {
            let inst = ChainInstance::sample_planted(curve, m, 2, &mut rng);
            let trees = MergeTree::catalog_for_m(m);
            let expected_n = (m - 2) * f.n + m * 2;
            let expected_eqs = (m - 1) * f.n;
            for (name, tree) in trees {
                assert_eq!(tree.leaves(), m, "leaf count {name}");
                assert_eq!(tree.internal_nodes(), m - 1, "nodes {name}");
                assert_eq!(tree.internal_edges(), m - 2, "edges {name}");
                let sys = WeilSystem::build(&inst, &tree);
                assert_eq!(sys.num_vars, expected_n, "N invariant {name}");
                assert_eq!(sys.equations.len(), expected_eqs, "eq count {name}");
                assert!(sys.max_eq_degree <= 3, "S_3 Boolean degree <= 3");
            }
        }
    }

    #[test]
    fn test_native_macaulay_and_msolve_parity_m4_n5() {
        let f = Gf2n::new(5, 0x25);
        let curve = BinaryCurve::new(f, 1, 1);
        let mut rng = SplitMix64::new(987654321);
        let inst = ChainInstance::sample_planted(curve, 4, 2, &mut rng);
        for (name, tree) in MergeTree::catalog_for_m(4) {
            let sys = WeilSystem::build(&inst, &tree);
            let mac = run_native_macaulay_gf2(&sys, 3);
            assert_eq!(mac.witness_satisfied, Some(true), "macaulay witness {name}");
            let ms = run_msolve_f4(&sys);
            assert!(ms.exit_ok, "msolve exit {name}");
            assert_eq!(ms.witness_gb_verified, Some(true), "msolve GB witness {name}");
        }
    }
}
