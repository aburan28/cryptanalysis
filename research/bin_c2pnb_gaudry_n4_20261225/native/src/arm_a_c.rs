#![forbid(unsafe_code)]

use crate::bigint::{weil_order_pow2, BigUint};
use crate::gf2::{count_e_f16, is_prime_usize, BinCurve, EcPoint, Tower4};

#[derive(Clone, Debug)]
pub struct C2pnbRowSpec {
    pub name: &'static str,
    pub k: usize,
    pub trace_t: i64,
    pub cofactor_h: u64,
    pub r_dec: &'static str,
    pub frozen_rho_bits: f64,
    pub expected_factors: usize,
    pub expected_subspaces: usize,
}

pub const C2PNB_SPECS: [C2pnbRowSpec; 5] = [
    C2pnbRowSpec {
        name: "c2pnb176v1",
        k: 11,
        trace_t: 147,
        cofactor_h: 65390,
        r_dec: "1464764815784035076424479112383122688505483765421",
        frozen_rho_bits: 78.10,
        expected_factors: 3,
        expected_subspaces: 8,
    },
    C2pnbRowSpec {
        name: "c2pnb208w1",
        k: 13,
        trace_t: 441,
        cofactor_h: 65096,
        r_dec: "6319530221984476934661765632900719012846431750114578083741",
        frozen_rho_bits: 93.98,
        expected_factors: 5,
        expected_subspaces: 32,
    },
    C2pnbRowSpec {
        name: "c2pnb272w1",
        k: 17,
        trace_t: 251,
        cofactor_h: 65286,
        r_dec: "116235492452543488393823301680748870034491124166583946466668991869818652235041",
        frozen_rho_bits: 125.78,
        expected_factors: 17,
        expected_subspaces: 131072,
    },
    C2pnbRowSpec {
        name: "c2pnb304w1",
        k: 19,
        trace_t: 467,
        cofactor_h: 65070,
        r_dec: "500884825900595933307132795674658837818095809137913478977332553047879960661308247049501",
        frozen_rho_bits: 141.71,
        expected_factors: 3,
        expected_subspaces: 8,
    },
    C2pnbRowSpec {
        name: "c2pnb368w1",
        k: 23,
        trace_t: 145,
        cofactor_h: 65392,
        r_dec: "9194196556002283250851893699199753471497656173851998515361706855000304737080699826013007012009780734318951",
        frozen_rho_bits: 173.57,
        expected_factors: 3,
        expected_subspaces: 8,
    },
];

#[derive(Clone, Debug)]
pub struct ArmARowResult {
    pub name: String,
    pub m_deg: usize,
    pub k: usize,
    pub trace_t: i64,
    pub h_cofactor: u64,
    pub gcd_h_r_is_one: bool,
    pub subfield_base_empty_in_g: bool,
    pub r_log2: f64,
    pub rho_orbit_size: usize,
    pub matched_rho_bits: f64,
    pub rho_diff_from_frozen: f64,
    pub ord_k_q16: usize,
    pub phi_stable_factors: usize,
    pub phi_stable_subspaces: usize,
    pub all_checks_pass: bool,
}

#[derive(Clone, Debug)]
pub struct ArmAResult {
    pub rows: Vec<ArmARowResult>,
    pub verified_count: usize,
    pub toy_subfield_g_hits: usize,
    pub toy_subfield_cofactor_hits: usize,
    pub toy_subfield_control_pass: bool,
}

pub fn mult_order(base: usize, modulus: usize) -> usize {
    let mut cur = base % modulus;
    assert_ne!(cur, 0);
    let mut ord = 1usize;
    while cur != 1 {
        cur = (cur * base) % modulus;
        ord += 1;
        assert!(ord <= modulus);
    }
    ord
}

pub fn run_arm_a() -> ArmAResult {
    let mut rows = Vec::new();
    let mut verified_count = 0usize;

    for spec in &C2PNB_SPECS {
        let h_from_t = (1u64 << 16) + 1 - (spec.trace_t as u64);
        let h_matches = h_from_t == spec.cofactor_h;
        let nk = weil_order_pow2(spec.trace_t, 16, spec.k);
        let h_big = BigUint::from_u64(spec.cofactor_h);
        let (r_comp, rem) = nk.div_rem(&h_big);
        let weil_divides_exact = rem.is_zero();
        let r_pub = BigUint::from_dec_str(spec.r_dec);
        let r_matches_published = r_comp == r_pub;
        let gcd_h_r_is_one = BigUint::gcd(&h_big, &r_comp).is_one();
        let subfield_base_empty_in_g = h_matches && weil_divides_exact && gcd_h_r_is_one;

        let r_log2 = r_comp.log2_f64();
        let rho_orbit_size = 2 * spec.k;
        let matched_rho_bits =
            0.5 * (std::f64::consts::PI.log2() + r_log2 - ((4 * spec.k) as f64).log2());
        let rho_diff_from_frozen = (matched_rho_bits - spec.frozen_rho_bits).abs();

        let q16_mod_k = (1usize << 16) % spec.k;
        let ord_k_q16 = mult_order(q16_mod_k, spec.k);
        let phi_stable_factors = 1 + (spec.k - 1) / ord_k_q16;
        let phi_stable_subspaces = 1usize << phi_stable_factors;

        let all_checks_pass = h_matches
            && weil_divides_exact
            && r_matches_published
            && gcd_h_r_is_one
            && subfield_base_empty_in_g
            && rho_diff_from_frozen <= 0.05
            && phi_stable_factors == spec.expected_factors
            && phi_stable_subspaces == spec.expected_subspaces;
        if all_checks_pass {
            verified_count += 1;
        }
        rows.push(ArmARowResult {
            name: spec.name.to_string(),
            m_deg: 16 * spec.k,
            k: spec.k,
            trace_t: spec.trace_t,
            h_cofactor: spec.cofactor_h,
            gcd_h_r_is_one,
            subfield_base_empty_in_g,
            r_log2,
            rho_orbit_size,
            matched_rho_bits,
            rho_diff_from_frozen,
            ord_k_q16,
            phi_stable_factors,
            phi_stable_subspaces,
            all_checks_pass,
        });
    }

    // Toy subfield-base positive/negative control on E / F_{2^4}: y^2 + xy = x^3 + 9 (t=+5, h=12) over F_{2^{20}}
    let curve = BinCurve::new(5, 0, 9);
    assert_eq!(count_e_f16(0, 9), 12);
    // Collect all F_{2^4}-rational points E(F_{2^4}) inside E(F_{2^{20}})
    let mut sub_pts = Vec::new();
    for x16 in 0..16u16 {
        let x_ext = Tower4::embed_f16(x16);
        if let Some((p1, p2)) = curve.lift_x(x_ext) {
            // Check y is also in F_{2^4} (fixed by pi_4)
            if curve.frob4(p1) == p1 {
                sub_pts.push(p1);
            }
            if p2 != p1 && curve.frob4(p2) == p2 {
                sub_pts.push(p2);
            }
        }
    }
    // Every finite point in E(F_{2^4}) plus Inf has size 12
    assert_eq!(sub_pts.len() + 1, 12);
    let mut sub_set = std::collections::HashSet::new();
    sub_set.insert(EcPoint::Inf);
    for &p in &sub_pts {
        sub_set.insert(p);
    }

    // Find a generator G_pt of prime-order subgroup G (r5 = #E(F_{2^{20}}) / 12, gcd(12, r5) = 1)
    let n5 = weil_order_pow2(5, 4, 5).to_dec_str().parse::<u64>().unwrap();
    let r5 = n5 / 12;
    assert_eq!(n5 % 12, 0);
    let mut g_pt = EcPoint::Inf;
    for x0 in 1..32u16 {
        if let Some((p, _)) = curve.lift_x([x0, 0, 0, 0]) {
            let cand = curve.scalar_mul(12, p);
            if cand != EcPoint::Inf && curve.scalar_mul(r5, cand) == EcPoint::Inf {
                g_pt = cand;
                break;
            }
        }
    }
    assert_ne!(g_pt, EcPoint::Inf);

    // Since E(F_{2^4}) is closed under addition, any sum of points in E(F_{2^4}) stays in E(F_{2^4}).
    // Check 64 nontrivial targets in G vs 11 nontrivial targets in E(F_{2^4}).
    let mut toy_subfield_g_hits = 0usize;
    for s in 1..=64u64 {
        let tgt = curve.scalar_mul(s, g_pt);
        if sub_set.contains(&tgt) {
            toy_subfield_g_hits += 1;
        }
    }
    let mut toy_subfield_cofactor_hits = 0usize;
    for &tgt in &sub_pts {
        // Check if tgt is expressible as P1 + P2 with P1, P2 in E(F_{2^4})
        'pair: for &p1 in &sub_pts {
            for &p2 in &sub_pts {
                if curve.add(p1, p2) == tgt {
                    toy_subfield_cofactor_hits += 1;
                    break 'pair;
                }
            }
        }
    }
    let toy_subfield_control_pass = toy_subfield_g_hits == 0 && toy_subfield_cofactor_hits == sub_pts.len();

    ArmAResult {
        rows,
        verified_count,
        toy_subfield_g_hits,
        toy_subfield_cofactor_hits,
        toy_subfield_control_pass,
    }
}

#[derive(Clone, Debug)]
pub struct PrimeNullRow {
    pub p_deg: usize,
    pub category: String,
    pub is_prime: bool,
    pub proper_subfields: usize,
    pub has_quartic_n4_tower: bool,
    pub ord_p_2: usize,
    pub frob_stable_factors: usize,
    pub is_primitive_prime_holdn: bool,
    pub boolean_weil_eqs: usize,
    pub s4_boolean_vars_m3: usize,
}

#[derive(Clone, Debug)]
pub struct PrimeFieldControl {
    pub curve_name: String,
    pub extension_deg_n: usize,
    pub proper_subfields: usize,
    pub frob_order: usize,
    pub has_char2_square_reduction: bool,
    pub transfers_gaudry_n4: bool,
}

#[derive(Clone, Debug)]
pub struct ArmCResult {
    pub toy_prime_rows: Vec<PrimeNullRow>,
    pub deployed_c2tnb_rows: Vec<PrimeNullRow>,
    pub prime_field_controls: Vec<PrimeFieldControl>,
    pub all_zero_subfields: bool,
    pub all_zero_quartic_towers: bool,
    pub holdn_primitive_separation_ok: bool,
    pub transfers_to_prime_field_fp: bool,
    pub arm_c_pass: bool,
}

fn eval_prime_null(p: usize, category: &str) -> PrimeNullRow {
    let is_pr = is_prime_usize(p);
    let proper_subfields = (2..p).filter(|&d| p.is_multiple_of(d)).count();
    let has_quartic_n4_tower = p.is_multiple_of(4);
    let ord_p_2 = mult_order(2, p);
    let frob_stable_factors = 1 + (p - 1) / ord_p_2;
    let is_primitive_prime_holdn = ord_p_2 == p - 1;
    // Without a subfield of index n=4, full-extension boolean Weil descent over F_2
    // forces p equations over F_2 (linear growth in p, collapsing the fixed-n Gaudry-Diem regime).
    let boolean_weil_eqs = p;
    let s4_boolean_vars_m3 = 3 * p.div_ceil(3);
    PrimeNullRow {
        p_deg: p,
        category: category.to_string(),
        is_prime: is_pr,
        proper_subfields,
        has_quartic_n4_tower,
        ord_p_2,
        frob_stable_factors,
        is_primitive_prime_holdn,
        boolean_weil_eqs,
        s4_boolean_vars_m3,
    }
}

pub fn run_arm_c() -> ArmCResult {
    let toy_prime_rows: Vec<PrimeNullRow> = [19, 23, 29, 31, 37]
        .into_iter()
        .map(|p| eval_prime_null(p, "toy_prime_null"))
        .collect();
    let deployed_c2tnb_rows: Vec<PrimeNullRow> = [191, 239, 359, 431]
        .into_iter()
        .map(|p| eval_prime_null(p, "deployed_c2tnb"))
        .collect();

    let all_zero_subfields = toy_prime_rows
        .iter()
        .chain(deployed_c2tnb_rows.iter())
        .all(|r| r.is_prime && r.proper_subfields == 0);
    let all_zero_quartic_towers = toy_prime_rows
        .iter()
        .chain(deployed_c2tnb_rows.iter())
        .all(|r| !r.has_quartic_n4_tower);

    // HOLD-N exact separation: 19, 29, 37 have f=2 (primitive primes); 31 has ord=5, f=7 (non-primitive!)
    let r19 = toy_prime_rows.iter().find(|r| r.p_deg == 19).unwrap();
    let r29 = toy_prime_rows.iter().find(|r| r.p_deg == 29).unwrap();
    let r31 = toy_prime_rows.iter().find(|r| r.p_deg == 31).unwrap();
    let r37 = toy_prime_rows.iter().find(|r| r.p_deg == 37).unwrap();
    let holdn_primitive_separation_ok = r19.is_primitive_prime_holdn
        && r19.frob_stable_factors == 2
        && r29.is_primitive_prime_holdn
        && r29.frob_stable_factors == 2
        && r37.is_primitive_prime_holdn
        && r37.frob_stable_factors == 2
        && !r31.is_primitive_prime_holdn
        && r31.ord_p_2 == 5
        && r31.frob_stable_factors == 7;

    let prime_field_controls = vec![
        PrimeFieldControl {
            curve_name: "secp256k1".to_string(),
            extension_deg_n: 1,
            proper_subfields: 0,
            frob_order: 1,
            has_char2_square_reduction: false,
            transfers_gaudry_n4: false,
        },
        PrimeFieldControl {
            curve_name: "NIST-P256".to_string(),
            extension_deg_n: 1,
            proper_subfields: 0,
            frob_order: 1,
            has_char2_square_reduction: false,
            transfers_gaudry_n4: false,
        },
    ];
    let transfers_to_prime_field_fp = prime_field_controls.iter().any(|c| c.transfers_gaudry_n4);
    let arm_c_pass = all_zero_subfields
        && all_zero_quartic_towers
        && holdn_primitive_separation_ok
        && !transfers_to_prime_field_fp;

    ArmCResult {
        toy_prime_rows,
        deployed_c2tnb_rows,
        prime_field_controls,
        all_zero_subfields,
        all_zero_quartic_towers,
        holdn_primitive_separation_ok,
        transfers_to_prime_field_fp,
        arm_c_pass,
    }
}
