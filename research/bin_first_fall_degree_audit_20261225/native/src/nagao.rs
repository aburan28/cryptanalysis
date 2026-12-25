#![forbid(unsafe_code)]

use std::collections::{BTreeMap, BTreeSet};

use crate::bool_algebra::{
    bitrow_rank, compute_d_fake_ff, compute_d_reg, compute_d_true_ff_verified, BitRow,
    EchelonBasis,
};
use crate::gf2n::{weil_descend_s3, Gf2n, SplitMix64};
use crate::msolve::run_msolve_boolean;

/// Monomial in R = F_2[x_0, ..., x_{N-1}] as exponent tuple `[e_0, e_1, e_2]` (for N <= 3).
pub type Exp3 = [u8; 3];

/// Polynomial in R = F_2[x_0, x_1, x_2] represented as sorted distinct exponent tuples.
pub type RPoly = Vec<Exp3>;

pub fn r_mono_deg(m: Exp3) -> usize {
    (m[0] as usize) + (m[1] as usize) + (m[2] as usize)
}

pub fn r_deg(p: &[Exp3]) -> isize {
    p.iter().map(|&m| r_mono_deg(m) as isize).max().unwrap_or(-1)
}

pub fn r_mul_mono(p: &[Exp3], m: Exp3) -> RPoly {
    let mut set: BTreeSet<Exp3> = BTreeSet::new();
    for &t in p {
        let prod = [t[0] + m[0], t[1] + m[1], t[2] + m[2]];
        if !set.remove(&prod) {
            set.insert(prod);
        }
    }
    set.into_iter().collect()
}

/// Reduce an RPoly modulo S_fe = {x_i^2 + x_i} into a Boolean bitmask polynomial.
pub fn reduce_mod_sfe(p: &[Exp3], nvars: usize) -> Vec<u16> {
    let mut counts: BTreeMap<u16, u8> = BTreeMap::new();
    for &t in p {
        let mut mask = 0u16;
        for (i, &exp) in t.iter().enumerate().take(nvars) {
            if exp > 0 {
                mask |= 1u16 << i;
            }
        }
        let e = counts.entry(mask).or_insert(0);
        *e ^= 1;
    }
    counts
        .into_iter()
        .filter_map(|(m, c)| if c != 0 { Some(m) } else { None })
        .collect()
}

pub fn field_equations_r(nvars: usize) -> Vec<RPoly> {
    let mut out = Vec::with_capacity(nvars);
    for i in 0..nvars {
        let mut sq = [0u8; 3];
        let mut lin = [0u8; 3];
        sq[i] = 2;
        lin[i] = 1;
        let mut p = vec![lin, sq];
        p.sort();
        out.push(p);
    }
    out
}

fn all_r_monos_up_to(nvars: usize, max_d: usize) -> Vec<Exp3> {
    let mut out = Vec::new();
    let e0_max = if nvars >= 1 { max_d } else { 0 };
    let e1_max = if nvars >= 2 { max_d } else { 0 };
    let e2_max = if nvars >= 3 { max_d } else { 0 };
    for e0 in 0..=e0_max {
        for e1 in 0..=e1_max {
            if e0 + e1 > max_d {
                break;
            }
            for e2 in 0..=e2_max {
                if e0 + e1 + e2 > max_d {
                    break;
                }
                out.push([e0 as u8, e1 as u8, e2 as u8]);
            }
        }
    }
    out
}

/// Compute exact Nagao Def. 5 true first fall degree d_F in R = F_2[x_0..x_{N-1}]
/// under the equality reading of condition (1).
/// Specifically, least D >= 1 such that dim(W_{<= D} \cap R_{< D}) > dim(W_{< D}),
/// where W_{<= D} = span { m * f : f in gens, deg_R(m * f) <= D }.
pub fn nagao_true_ffd_r(nvars: usize, gens: &[RPoly], max_d: usize) -> usize {
    let mut prev_span_dim = 0usize;
    for d in 1..=max_d {
        // Order all monomials of degree <= d HIGH-DEGREE FIRST.
        let mut monos = all_r_monos_up_to(nvars, d);
        monos.sort_by(|&a, &b| r_mono_deg(b).cmp(&r_mono_deg(a)).then_with(|| b.cmp(&a)));
        let top_end = monos.iter().take_while(|&&m| r_mono_deg(m) == d).count();
        let mut mono_idx: BTreeMap<Exp3, usize> = BTreeMap::new();
        for (i, &m) in monos.iter().enumerate() {
            mono_idx.insert(m, i);
        }
        let nwords = monos.len().div_ceil(64).max(1);
        let mut basis = EchelonBasis::new();
        for f in gens {
            let df = r_deg(f);
            if df < 0 || (df as usize) > d {
                continue;
            }
            let max_mdeg = d - (df as usize);
            for m in all_r_monos_up_to(nvars, max_mdeg) {
                let prod = r_mul_mono(f, m);
                let mut row = BitRow::zero(nwords);
                for term in prod {
                    if let Some(&c) = mono_idx.get(&term) {
                        row.xor_bit(c);
                    }
                }
                basis.add(row);
            }
        }
        // Top-degree projection rank:
        let top_rows: Vec<BitRow> = basis
            .pivots
            .values()
            .map(|r| {
                let mut pr = BitRow::zero(nwords);
                let fw = top_end >> 6;
                let rb = top_end & 63;
                pr.words[..fw].copy_from_slice(&r.words[..fw]);
                if rb > 0 {
                    pr.words[fw] = r.words[fw] & ((1u64 << rb) - 1);
                }
                pr
            })
            .collect();
        let top_rank = bitrow_rank(&top_rows);
        let low_dim = basis.rank() - top_rank;
        if d >= 2 && low_dim > prev_span_dim {
            return d;
        }
        // Also handle D=1 producing constant 1 from linear combinations of degree-1 gens.
        if d == 1 && low_dim > prev_span_dim {
            // Check if a constant generator already existed at deg 0.
            let has_const = gens.iter().any(|f| r_deg(f) == 0);
            if !has_const {
                return 1;
            }
        }
        prev_span_dim = basis.rank();
    }
    max_d + 1
}

/// Compute exact Nagao Def. 6 fake first fall degree d'_F (reduced mod S_fe before checking degree)
/// AND whether hypothesis U-4 (`max_i deg_R(g_i * f_i) <= d'_F`) is satisfied at `d'_F`!
pub fn nagao_fake_ffd_and_u4(nvars: usize, gens: &[RPoly], max_d: usize) -> (usize, bool) {
    let all_masks: Vec<u16> = (0..(1u16 << nvars)).collect();
    // Precompute reduced generators and their products by every squarefree monomial.
    let mut prev_span_dim = 0usize;

    for d in 1..=max_d {
        let mut monos: Vec<u16> = all_masks
            .iter()
            .copied()
            .filter(|&m| (m.count_ones() as usize) <= d)
            .collect();
        monos.sort_by(|&a, &b| b.count_ones().cmp(&a.count_ones()).then_with(|| b.cmp(&a)));
        let top_end = monos
            .iter()
            .take_while(|&&m| (m.count_ones() as usize) == d)
            .count();
        let mut mono_idx = vec![None; 1usize << nvars];
        for (i, &m) in monos.iter().enumerate() {
            mono_idx[m as usize] = Some(i);
        }
        let nwords = monos.len().div_ceil(64).max(1);

        let mut basis_all = EchelonBasis::new();
        let mut basis_u4 = EchelonBasis::new();

        for f in gens {
            let df_unred = r_deg(f);
            if df_unred < 0 {
                continue;
            }
            let f_red = reduce_mod_sfe(f, nvars);
            if f_red.is_empty() {
                // Inertness: generators vanishing mod S_fe (such as X_j^2 + X_j) contribute nothing!
                continue;
            }
            for &mult in &all_masks {
                // Reduced product in B:
                let mut counts: BTreeMap<u16, u8> = BTreeMap::new();
                for &tm in &f_red {
                    let p = tm | mult;
                    let e = counts.entry(p).or_insert(0);
                    *e ^= 1;
                }
                let prod_red: Vec<u16> = counts
                    .into_iter()
                    .filter_map(|(m, c)| if c != 0 { Some(m) } else { None })
                    .collect();
                let deg_red = prod_red
                    .iter()
                    .map(|&m| m.count_ones() as usize)
                    .max()
                    .unwrap_or(0);
                if prod_red.is_empty() || deg_red > d {
                    continue;
                }
                let mut row = BitRow::zero(nwords);
                for pm in prod_red {
                    if let Some(c) = mono_idx[pm as usize] {
                        row.xor_bit(c);
                    }
                }
                basis_all.add(row.clone());

                // U-4 condition: unreduced product deg_R(mult * f) <= d
                let mult_deg = mult.count_ones() as usize;
                if (df_unred as usize) + mult_deg <= d {
                    basis_u4.add(row);
                }
            }
        }

        let proj_low = |b: &EchelonBasis| -> usize {
            let top_rows: Vec<BitRow> = b
                .pivots
                .values()
                .map(|r| {
                    let mut pr = BitRow::zero(nwords);
                    let fw = top_end >> 6;
                    let rb = top_end & 63;
                    pr.words[..fw].copy_from_slice(&r.words[..fw]);
                    if rb > 0 {
                        pr.words[fw] = r.words[fw] & ((1u64 << rb) - 1);
                    }
                    pr
                })
                .collect();
            b.rank() - bitrow_rank(&top_rows)
        };

        let low_all = proj_low(&basis_all);
        if d >= 2 && low_all > prev_span_dim {
            let low_u4 = proj_low(&basis_u4);
            let u4_holds = low_u4 > prev_span_dim;
            return (d, u4_holds);
        }
        if d == 1 && low_all > prev_span_dim {
            let has_const = gens.iter().any(|f| {
                let fr = reduce_mod_sfe(f, nvars);
                !fr.is_empty() && fr.iter().all(|&m| m == 0)
            });
            if !has_const {
                let low_u4 = proj_low(&basis_u4);
                return (1, low_u4 > prev_span_dim);
            }
        }
        prev_span_dim = basis_all.rank();
    }
    (max_d + 1, false)
}

#[derive(Clone, Debug)]
pub struct NagaoWitnessReport {
    pub name: String,
    pub nvars: usize,
    pub d_fake_no_sfe: usize,
    pub d_fake_with_sfe: usize,
    pub fake_inert: bool,
    pub d_true_outside: usize,
    pub d_true_inside: usize,
    pub u4_holds: bool,
    pub refutes_both_placements: bool,
}

#[derive(Clone, Debug)]
pub struct NagaoSweepReport {
    pub witness_a: NagaoWitnessReport,
    pub witness_b: NagaoWitnessReport,
    pub random_pairs: usize,
    pub random_violations_inside: usize,
    pub random_violations_outside: usize,
    pub random_reverse_count: usize,
    pub random_fake_inert_count: usize,
    pub random_u4_discharged: usize,
    pub random_u4_sound: usize,
    pub random_u4_false_positives: usize,
}

pub fn eval_nagao_witness(name: &str, nvars: usize, gens: &[RPoly]) -> NagaoWitnessReport {
    let mut gens_with_sfe = gens.to_vec();
    gens_with_sfe.extend(field_equations_r(nvars));

    let (d_fake_no_sfe, u4_holds) = nagao_fake_ffd_and_u4(nvars, gens, 5);
    let (d_fake_with_sfe, _) = nagao_fake_ffd_and_u4(nvars, &gens_with_sfe, 5);
    let d_true_outside = nagao_true_ffd_r(nvars, gens, 5);
    let d_true_inside = nagao_true_ffd_r(nvars, &gens_with_sfe, 5);

    NagaoWitnessReport {
        name: name.to_string(),
        nvars,
        d_fake_no_sfe,
        d_fake_with_sfe,
        fake_inert: d_fake_no_sfe == d_fake_with_sfe,
        d_true_outside,
        d_true_inside,
        u4_holds,
        refutes_both_placements: d_true_outside > d_fake_no_sfe && d_true_inside > d_fake_no_sfe,
    }
}

pub fn run_nagao_lemma4_audit(num_pairs: usize, seed: u64) -> NagaoSweepReport {
    // Witness A (N=2, non-multilinear): f1 = X^2 Y, f2 = X Y + X
    let witness_a_gens = vec![vec![[2, 1, 0]], vec![[1, 0, 0], [1, 1, 0]]];
    let witness_a = eval_nagao_witness("Witness-A (N=2, X^2 Y, XY+X)", 2, &witness_a_gens);

    // Witness B (N=3, multilinear): f1 = X1 X2 + X3, f2 = X1 X3 + X2
    let witness_b_gens = vec![
        vec![[0, 0, 1], [1, 1, 0]],
        vec![[0, 1, 0], [1, 0, 1]],
    ];
    let witness_b = eval_nagao_witness(
        "Witness-B (N=3 multilinear, X1X2+X3, X1X3+X2)",
        3,
        &witness_b_gens,
    );

    // Random multilinear pairs at N=3 (degree-2 multilinear polynomials over F_2[x0,x1,x2]).
    let mut rng = SplitMix64::new(seed);
    let deg2_monos: [Exp3; 3] = [[1, 1, 0], [1, 0, 1], [0, 1, 1]];
    let low_monos: [Exp3; 4] = [[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]];

    let mut random_violations_inside = 0usize;
    let mut random_violations_outside = 0usize;
    let mut random_reverse_count = 0usize;
    let mut random_fake_inert_count = 0usize;
    let mut random_u4_discharged = 0usize;
    let mut random_u4_sound = 0usize;
    let mut random_u4_false_positives = 0usize;

    let sample_quad_ml = |rng: &mut SplitMix64| -> RPoly {
        let mut p = Vec::new();
        // Ensure at least one degree-2 multilinear monomial so deg == 2.
        let hi_bits = (rng.next_usize(7) + 1) as u8;
        for (i, &m) in deg2_monos.iter().enumerate() {
            if ((hi_bits >> i) & 1) != 0 {
                p.push(m);
            }
        }
        let lo_bits = rng.next_usize(16) as u8;
        for (i, &m) in low_monos.iter().enumerate() {
            if ((lo_bits >> i) & 1) != 0 {
                p.push(m);
            }
        }
        p.sort();
        p
    };

    for _ in 0..num_pairs {
        let f1 = sample_quad_ml(&mut rng);
        let f2 = sample_quad_ml(&mut rng);
        let gens = vec![f1, f2];
        let mut gens_in = gens.clone();
        gens_in.extend(field_equations_r(3));

        let (d_fake, u4_holds) = nagao_fake_ffd_and_u4(3, &gens, 4);
        let (d_fake_in, _) = nagao_fake_ffd_and_u4(3, &gens_in, 4);
        if d_fake == d_fake_in {
            random_fake_inert_count += 1;
        }
        let d_true_in = nagao_true_ffd_r(3, &gens_in, 4);
        let d_true_out = nagao_true_ffd_r(3, &gens, 4);

        if d_true_in > d_fake {
            random_violations_inside += 1;
        }
        if d_true_out > d_fake {
            random_violations_outside += 1;
        }
        if d_true_in < d_fake {
            random_reverse_count += 1;
        }
        if u4_holds {
            random_u4_discharged += 1;
            if d_true_in <= d_fake {
                random_u4_sound += 1;
            } else {
                random_u4_false_positives += 1;
            }
        }
    }

    NagaoSweepReport {
        witness_a,
        witness_b,
        random_pairs: num_pairs,
        random_violations_inside,
        random_violations_outside,
        random_reverse_count,
        random_fake_inert_count,
        random_u4_discharged,
        random_u4_sound,
        random_u4_false_positives,
    }
}

#[derive(Clone, Debug)]
pub struct LinearRecombReport {
    pub nvars: usize,
    pub d_true_ff_original: usize,
    pub d_true_ff_recombined: usize,
    pub d_f4_original: usize,
    pub d_f4_recombined: usize,
    pub identical_solution_set: bool,
    pub ideal_equal_at_d3: bool,
}

/// Invertible GL_3(F_2) recombination raising d_true_ff from 2 to 3 while preserving the ideal!
/// F  = { x0*x1 + x2, x0*x1 + x0, x0*x1*x2 + x1 + 1 }
/// F' = { x0*x1 + x2, x0 + x2,    x0*x1*x2 + x1 + 1 }  (Row 2 <- Row 1 + Row 2, det(A) = 1 over F_2)
pub fn run_linear_recombination_witness() -> LinearRecombReport {
    // Masks: 1=0, x0=1, x1=2, x2=4, x0x1=3, x0x1x2=7
    let f_orig: Vec<Vec<u16>> = vec![vec![3, 4], vec![1, 3], vec![0, 2, 7]];
    let f_rec: Vec<Vec<u16>> = vec![vec![3, 4], vec![1, 4], vec![0, 2, 7]];

    let (d_orig, ok1, _, _) = compute_d_true_ff_verified(3, &f_orig, 3);
    let (d_rec, ok2, _, _) = compute_d_true_ff_verified(3, &f_rec, 3);
    assert!(ok1 && ok2);

    // Verify identical Boolean variety across all 8 assignments.
    let mut same_var = true;
    for x in 0u16..8 {
        let z1 = f_orig
            .iter()
            .all(|eq| crate::bool_algebra::eval_bool_poly(eq, x) == 0);
        let z2 = f_rec
            .iter()
            .all(|eq| crate::bool_algebra::eval_bool_poly(eq, x) == 0);
        if z1 != z2 {
            same_var = false;
        }
    }
    let (_, b_orig, _) = crate::bool_algebra::closure_filtered(3, &f_orig, 3, 32);
    let (_, b_rec, _) = crate::bool_algebra::closure_filtered(3, &f_rec, 3, 32);
    let ideal_eq = crate::bool_algebra::subspaces_equal(&b_orig, &b_rec);

    let ms1 = run_msolve_boolean(3, &f_orig);
    let ms2 = run_msolve_boolean(3, &f_rec);

    LinearRecombReport {
        nvars: 3,
        d_true_ff_original: d_orig,
        d_true_ff_recombined: d_rec,
        d_f4_original: ms1.d_f4,
        d_f4_recombined: ms2.d_f4,
        identical_solution_set: same_var,
        ideal_equal_at_d3: ideal_eq,
    }
}

#[derive(Clone, Debug)]
pub struct CosetShiftEntry {
    pub shift: u32,
    pub d_fake_ff: usize,
    pub d_true_ff: usize,
    pub d_reg: usize,
    pub d_f4: usize,
}

#[derive(Clone, Debug)]
pub struct CosetShiftCaseReport {
    pub n: usize,
    pub n_prime: usize,
    pub x_r: u32,
    pub entries: Vec<CosetShiftEntry>,
    pub d_true_ff_varies: bool,
    pub d_f4_varies: bool,
}

pub fn run_coset_shift_case(
    n: usize,
    modulus: u32,
    a6: u32,
    basis: &[u32],
    x_r: u32,
    shifts: &[u32],
) -> CosetShiftCaseReport {
    let gf = Gf2n::new(n, modulus);
    let mut entries = Vec::with_capacity(shifts.len());
    for &shift in shifts {
        let (nvars, eqs) = weil_descend_s3(gf, a6, basis, x_r, shift);
        let (d_fake_ff, _) = compute_d_fake_ff(nvars, &eqs, 3);
        let (d_true_ff, agree, _, _) = compute_d_true_ff_verified(nvars, &eqs, 3);
        assert!(agree, "dual closure disagreement in coset shift sweep");
        let d_reg = compute_d_reg(nvars, &eqs, nvars.min(5));
        let ms = run_msolve_boolean(nvars, &eqs);
        assert!(ms.ok, "msolve failed in coset shift sweep");
        entries.push(CosetShiftEntry {
            shift,
            d_fake_ff,
            d_true_ff,
            d_reg,
            d_f4: ms.d_f4,
        });
    }
    let d_true_set: BTreeSet<usize> = entries.iter().map(|e| e.d_true_ff).collect();
    let d_f4_set: BTreeSet<usize> = entries.iter().map(|e| e.d_f4).collect();
    CosetShiftCaseReport {
        n,
        n_prime: basis.len(),
        x_r,
        entries,
        d_true_ff_varies: d_true_set.len() > 1,
        d_f4_varies: d_f4_set.len() > 1,
    }
}
