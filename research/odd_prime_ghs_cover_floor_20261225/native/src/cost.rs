//! Panel 3 (Cost Accounting): Three-metric (`M0`, `M1`, `M2`) comparison of charged
//! isogeny-walk + genus-`g` Jacobian index calculus vs Pollard rho across prime degrees
//! `n in {1, 3, 5, 7, 11}` and at cryptographic `q = 2^37, n = 7` (`259b` group).

#[derive(Clone, Debug)]
pub struct DegreeScalingRow {
    pub n: u32,
    pub ord2_n: u32,
    pub min_split_genus: u64,
    pub min_z2_genus: u64,
    pub min_odd_genus: u64,
    pub rho_exp_in_q: f64,
    pub walk_exp_in_q: f64,
    pub gttd_ic_m0_exp_in_q: f64,
    pub gttd_ic_m1_exp_in_q: f64,
    pub gttd_ic_m2_exp_in_q: f64,
    pub hits_per_class_exp: f64,
    pub transfers_to_prime_field_fp: bool,
    pub verdict: &'static str,
}

#[derive(Clone, Debug)]
pub struct Crypto259bRow {
    pub method: &'static str,
    pub scope: &'static str,
    pub m0_log2_ops: f64,
    pub m1_log2_mesh_at: f64,
    pub m2_log2_txm: f64,
    pub memory_log2_elems: f64,
    pub beats_rho_m0: bool,
    pub blocking_obstructions: &'static str,
}

pub fn build_degree_scaling_table() -> Vec<DegreeScalingRow> {
    vec![
        DegreeScalingRow {
            n: 1,
            ord2_n: 1,
            min_split_genus: 1,
            min_z2_genus: 1,
            min_odd_genus: 1,
            rho_exp_in_q: 0.5,
            walk_exp_in_q: f64::INFINITY,
            gttd_ic_m0_exp_in_q: f64::INFINITY,
            gttd_ic_m1_exp_in_q: f64::INFINITY,
            gttd_ic_m2_exp_in_q: f64::INFINITY,
            hits_per_class_exp: f64::NEG_INFINITY,
            transfers_to_prime_field_fp: false,
            verdict: "no-weil-descent-m<=1",
        },
        DegreeScalingRow {
            n: 3,
            ord2_n: 2,
            min_split_genus: 3,
            min_z2_genus: 3,
            min_odd_genus: 13,
            rho_exp_in_q: 1.5,
            walk_exp_in_q: 1.0,
            gttd_ic_m0_exp_in_q: 4.0 / 3.0,
            gttd_ic_m1_exp_in_q: 5.0 / 3.0,
            gttd_ic_m2_exp_in_q: 7.0 / 3.0,
            hits_per_class_exp: 0.5,
            transfers_to_prime_field_fp: false,
            verdict: "extension-weak-g3-classical-diem-ghs",
        },
        DegreeScalingRow {
            n: 5,
            ord2_n: 4,
            min_split_genus: 5,
            min_z2_genus: 25,
            min_odd_genus: 33,
            rho_exp_in_q: 2.5,
            walk_exp_in_q: 3.0,
            gttd_ic_m0_exp_in_q: 8.0 / 5.0,
            gttd_ic_m1_exp_in_q: 10.0 / 5.0,
            gttd_ic_m2_exp_in_q: 13.0 / 5.0,
            hits_per_class_exp: -0.5,
            transfers_to_prime_field_fp: false,
            verdict: "walk-loses-to-rho-and-hits-decay",
        },
        DegreeScalingRow {
            n: 7,
            ord2_n: 3,
            min_split_genus: 7,
            min_z2_genus: 161,
            min_odd_genus: 193,
            rho_exp_in_q: 3.5,
            walk_exp_in_q: 3.0,
            gttd_ic_m0_exp_in_q: 12.0 / 7.0,
            gttd_ic_m1_exp_in_q: 15.0 / 7.0,
            gttd_ic_m2_exp_in_q: 19.0 / 7.0,
            hits_per_class_exp: 0.5,
            transfers_to_prime_field_fp: false,
            verdict: "walk-dominates-ic-4div-only-nonhyp-no-fp-transfer",
        },
        DegreeScalingRow {
            n: 11,
            ord2_n: 10,
            min_split_genus: 1793,
            min_z2_genus: 4609,
            min_odd_genus: 5121,
            rho_exp_in_q: 5.5,
            walk_exp_in_q: 3.0,
            gttd_ic_m0_exp_in_q: 2.0 - 2.0 / 1793.0,
            gttd_ic_m1_exp_in_q: 2.5 - 2.5 / 1793.0,
            gttd_ic_m2_exp_in_q: 3.0 - 2.0 / 1793.0,
            hits_per_class_exp: 2.5,
            transfers_to_prime_field_fp: false,
            verdict: "exponential-genus-1793-kills-ic",
        },
    ]
}

/// Concrete three-metric (`M0, M1, M2`) cost audit at `q = 2^37, n = 7` (`259`-bit group).
/// Every constant is explicit and optimistic toward the attacker so any negative conclusion is airtight.
pub fn build_crypto_259b_table(fitted_c_split: f64) -> Vec<Crypto259bRow> {
    let log2_q = 37.0_f64;
    let log2_n = 7.0 * log2_q; // 259.0
    // Pollard rho on subgroup r ~ q^7 / 4 (257 bits): sqrt(pi * r / 2) ~ 2^128.83 group ops
    // (~2^132.3 field ops at ~11 F_{q^7}-muls/step)
    let rho_m0 = 0.5 * (log2_n - 2.0) + 0.5 * (std::f64::consts::PI / 2.0).log2() + 11.0_f64.log2();
    let rho_m1 = rho_m0; // parallelizable DP rho: AT = P * (T/P) = T (mesh routing negligible)
    let rho_m2 = rho_m0; // O(1) serial memory (or P * (T/P) = T)

    // Optimistic FREE-COVER hyperelliptic GTTD (2007) at g = 7 over F_q (ZERO walk cost!):
    // T_IC = (g - 2)! * q^(2 - 2/g) = 120 * q^(12/7), M_IC = q (2-LP graph), M_FB = q^(6/7)
    let log2_5fact = 120.0_f64.log2(); // 6.907
    let ic_m0 = log2_5fact + (12.0 / 7.0) * log2_q; // ~70.34
    let ic_mem = log2_q; // 37.0 (2-LP graph)
    // 2D-mesh AT for sparse LA on B = q^(6/7) rows: AT >= B^2.5 = q^(15/7)
    let ic_m1 = (15.0 / 7.0) * log2_q; // ~79.29
    let ic_m2 = ic_m0 + ic_mem; // ~107.34

    // Charged isogeny walk on 4 | #E(F_{q^7}):
    // Expected steps = q^3 / c_split (~q^3 / 12), ~64 F_{q^7}-ops per Elkies step + J_7 test
    let walk_steps_log2 = 3.0 * log2_q - fitted_c_split.max(1.0).log2();
    let walk_ops_log2 = walk_steps_log2 + 64.0_f64.log2(); // ~113.4
    let tot_m0 = (2.0_f64.powf(walk_ops_log2) + 2.0_f64.powf(ic_m0)).log2();
    // Walk is memoryless & embarrassingly parallel, so AT_tot ~ max(walk_ops, ic_m1) and TxM_tot ~ max(walk_ops, ic_m2)
    let tot_m1 = walk_ops_log2.max(ic_m1);
    let tot_m2 = walk_ops_log2.max(ic_m2);

    // Non-split 4 nmid #E(F_{q^7}): Z/2 (2 mod 4) or odd -> floor g >= 193
    // Even (g - 2)! alone is 191! > 2^1180!
    let log2_191fact: f64 = (2..=191).map(|k| f64::from(k).log2()).sum();
    let nonsplit_m0 = log2_191fact + (2.0 - 2.0 / 193.0) * log2_q;

    vec![
        Crypto259bRow {
            method: "Pollard Rho (baseline, F_{q^7})",
            scope: "all E / F_{q^7} (259b)",
            m0_log2_ops: rho_m0,
            m1_log2_mesh_at: rho_m1,
            m2_log2_txm: rho_m2,
            memory_log2_elems: 0.0,
            beats_rho_m0: false,
            blocking_obstructions: "none (generic baseline)",
        },
        Crypto259bRow {
            method: "Free g=7 GTTD IC (zero walk, optimistic hyperelliptic)",
            scope: "weak locus J_7 only (density ~12 q^-3 ~ 2^-107.4)",
            m0_log2_ops: ic_m0,
            m1_log2_mesh_at: ic_m1,
            m2_log2_txm: ic_m2,
            memory_log2_elems: ic_mem,
            beats_rho_m0: true,
            blocking_obstructions: "0% of (3,7) covers are hyperelliptic; F_q-descent & injective transfer unproved; density ~2^-107.4",
        },
        Crypto259bRow {
            method: "Charged Isogeny Walk + Optimistic g=7 GTTD IC",
            scope: "4 | #E(F_{q^7}) ordinary split classes only (~1/3 of curves, subject to v_2)",
            m0_log2_ops: tot_m0,
            m1_log2_mesh_at: tot_m1,
            m2_log2_txm: tot_m2,
            memory_log2_elems: ic_mem,
            beats_rho_m0: tot_m0 < rho_m0,
            blocking_obstructions: "walk dominates IC by >43b; fails on 4 nmid #E (~67%) and v_2=2 (q=3 mod 4); 0% hyperelliptic; no F_p transfer",
        },
        Crypto259bRow {
            method: "Non-split 4 nmid #E(F_{q^7}) GHS Cover (g >= 193)",
            scope: "odd-order or #E = 2 mod 4 (~67% of E / F_{q^7})",
            m0_log2_ops: nonsplit_m0,
            m1_log2_mesh_at: nonsplit_m0,
            m2_log2_txm: nonsplit_m0 + log2_q,
            memory_log2_elems: log2_q,
            beats_rho_m0: false,
            blocking_obstructions: "provably unreachable by any isogeny; g >= 193 (191! > 2^1180)",
        },
        Crypto259bRow {
            method: "Prime-field E(F_p) (n = 1, 259b)",
            scope: "all prime-field ECDLP targets (secp256k1 / P-256)",
            m0_log2_ops: rho_m0,
            m1_log2_mesh_at: rho_m1,
            m2_log2_txm: rho_m2,
            memory_log2_elems: 0.0,
            beats_rho_m0: false,
            blocking_obstructions: "transfers_to_prime_field_fp: false (n = 1 => m <= 1, zero Weil descent)",
        },
    ]
}
