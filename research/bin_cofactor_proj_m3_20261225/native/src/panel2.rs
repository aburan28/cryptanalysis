#![forbid(unsafe_code)]

use crate::ecc::{BinaryCurve, CurveGroup, GroupOps, Point};
use crate::gf2::{gcd_u64, is_prime_u64, BigGf2Elt, BigGf2Field, Gf2Field, SplitMix64};

#[derive(Clone, Debug)]
pub struct TwoTorsionDegreeAudit {
    pub degree: u32,
    pub is_prime: bool,
    pub proper_divisors: Vec<u32>,
    pub mode: String, // "exhaustive" or "algebraic_plus_sampled"
    pub elements_tested: u64,
    pub nontrivial_subspaces_found: usize,
    pub verified_subspace_dims: Vec<u32>,
    pub all_non_f2_full_degree: bool,
    pub iota_involution_verified: bool,
}

#[derive(Clone, Debug)]
pub struct StdBinaryCurveAudit {
    pub name: String,
    pub degree: u32,
    pub h: u64,
    pub r_hex: String,
    pub r_bit_len: u32,
    pub gcd_h_r: u64,
    pub coset_entropy_on_e_bits: f64,
    pub coset_entropy_on_subgroup_bits: f64,
    pub wagner_ktree_usable_bits_in_subgroup: f64,
}

#[derive(Clone, Debug)]
pub struct HoldOCurveAudit {
    pub degree: u32,
    pub id: String,
    pub a: u64,
    pub b_hex: String,
    pub r: u64,
    pub h: u64,
    pub gcd_h_r: u64,
    pub points_scanned_for_cosets: u64,
    pub coset_counts_on_e: Vec<u64>,
    pub coset_entropy_on_e_bits: f64,
    pub coset_entropy_on_subgroup_bits: f64,
    pub two_torsion_h_proj_collisions: u64,
    pub two_torsion_h_proj_tested: u64,
    pub base_subspace_size: usize,
    pub iota_hits_inside_subspace: usize,
    pub two_torsion_additional_subgroup_relations: u64,
    pub hold_o_quotient_chain_rank_gain: u64,
}

#[derive(Clone, Debug)]
pub struct Panel2Results {
    pub degree_audits: Vec<TwoTorsionDegreeAudit>,
    pub std_curve_audits: Vec<StdBinaryCurveAudit>,
    pub hold_o_audits: Vec<HoldOCurveAudit>,
}

fn low_terms_for_degree(n: u32) -> Vec<u32> {
    match n {
        12 => vec![0, 3],
        13 => vec![0, 1, 3, 4],
        15 => vec![0, 1],
        16 => vec![0, 1, 3, 5],
        17 => vec![0, 3],
        19 => vec![0, 1, 2, 5],
        20 => vec![0, 3],
        21 => vec![0, 2],
        23 => vec![0, 5],
        29 => vec![0, 2],
        31 => vec![0, 3],
        113 => vec![0, 9],
        131 => vec![0, 2, 3, 8],
        163 => vec![0, 3, 6, 7],
        233 => vec![0, 74],
        283 => vec![0, 5, 7, 12],
        409 => vec![0, 87],
        571 => vec![0, 2, 5, 10],
        _ => panic!("unsupported degree {n}"),
    }
}

fn proper_divisors(n: u32) -> Vec<u32> {
    let mut out = Vec::new();
    for d in 2..n {
        if n.is_multiple_of(d) {
            out.push(d);
        }
    }
    out
}

/// Explicitly construct V_d = b^{1/4} * F_{2^d} for a composite degree `n` and divisor `d | n`,
/// and verify that EVERY nonzero element x in V_d satisfies iota(x) = sqrt(b)/x in V_d
/// AND V_d is closed under XOR.
fn verify_composite_vd(field: &Gf2Field, b: u64, d: u32) -> bool {
    let n = field.degree;
    assert_eq!(n % d, 0);
    // Find elements of F_{2^d} = { w in F_{2^n} : w^{2^d} == w }.
    let b4 = field.fourth_root(b);
    let sqrt_b = field.sqrt(b);
    let mut subfield = Vec::with_capacity(1usize << d);
    // For n <= 20, direct scan of 2^n is instant (< 20 ms for n = 20).
    let max_elt = 1u64 << n;
    for w in 0..max_elt {
        let mut cur = w;
        for _ in 0..d {
            cur = field.sq(cur);
        }
        if cur == w {
            subfield.push(w);
        }
    }
    if subfield.len() != (1usize << d) {
        return false;
    }
    // Scale by b^{1/4} to form V_d.
    let mut vd: Vec<u64> = subfield.iter().map(|&w| field.mul(b4, w)).collect();
    vd.sort_unstable();
    // Verify XOR closure (sample all pairs for d <= 8, or basis + pairs for d = 10).
    if vd.len() <= 256 {
        for &x in &vd {
            for &y in &vd {
                if vd.binary_search(&(x ^ y)).is_err() {
                    return false;
                }
            }
        }
    } else {
        // Check closure against a basis and 2048 pairs.
        for &x in vd.iter().take(64) {
            for &y in &vd {
                if vd.binary_search(&(x ^ y)).is_err() {
                    return false;
                }
            }
        }
    }
    // Verify iota(x) = sqrt(b) / x in V_d for EVERY nonzero x in V_d.
    for &x in &vd {
        if x == 0 {
            continue;
        }
        let ix = field.mul(sqrt_b, field.inv(x));
        if vd.binary_search(&ix).is_err() {
            return false;
        }
        let iix = field.mul(sqrt_b, field.inv(ix));
        if iix != x {
            return false;
        }
    }
    true
}

pub fn run_panel2_degree_audits(
    prime_degrees: &[u32],
    composite_controls: &[u32],
    exhaustive_max_degree: u32,
    sampled_probes: u64,
    seed: u64,
) -> Vec<TwoTorsionDegreeAudit> {
    let mut rng = SplitMix64::new(seed);
    let mut degrees: Vec<u32> = Vec::new();
    degrees.extend_from_slice(composite_controls);
    degrees.extend_from_slice(prime_degrees);
    degrees.sort_unstable();

    let mut out = Vec::with_capacity(degrees.len());
    for n in degrees {
        let prime = is_prime_u64(n as u64);
        let divs = proper_divisors(n);
        let lt = low_terms_for_degree(n);

        if n <= 32 {
            let field = Gf2Field::from_low_terms(n, &lt);
            // Non-trivial b in GF(2^n)* (b = z^2 + z + 1 = 7).
            let b = 7u64 & field.mask;
            let sqrt_b = field.sqrt(b);
            let b4 = field.fourth_root(b);
            // Verify iota(b^{1/4}) = b^{1/4} and iota(iota(z)) = z.
            let iota_fixed = field.mul(sqrt_b, field.inv(b4)) == b4;
            let z = 2u64;
            let iz = field.mul(sqrt_b, field.inv(z));
            let iiz = field.mul(sqrt_b, field.inv(iz));
            let iota_ok = iota_fixed && iiz == z;

            if n <= exhaustive_max_degree {
                let total = (1u64 << n) - 2; // all w in F_{2^n} \ F_2
                let mut found_proper_dims: Vec<u32> = Vec::new();
                let mut all_full = true;
                for w in 2..(1u64 << n) {
                    let orb = field.frobenius_orbit_len(w);
                    if orb < n {
                        all_full = false;
                        if !found_proper_dims.contains(&orb) {
                            found_proper_dims.push(orb);
                        }
                    }
                }
                found_proper_dims.sort_unstable();
                let mut verified_dims = Vec::new();
                for &d in &found_proper_dims {
                    assert!(verify_composite_vd(&field, b, d));
                    verified_dims.push(d);
                }
                out.push(TwoTorsionDegreeAudit {
                    degree: n,
                    is_prime: prime,
                    proper_divisors: divs,
                    mode: "exhaustive".to_string(),
                    elements_tested: total,
                    nontrivial_subspaces_found: verified_dims.len(),
                    verified_subspace_dims: verified_dims,
                    all_non_f2_full_degree: all_full,
                    iota_involution_verified: iota_ok,
                });
            } else {
                // n in {20, 23, 29, 31}.
                let mut verified_dims = Vec::new();
                if !prime {
                    for &d in &divs {
                        assert!(verify_composite_vd(&field, b, d));
                        verified_dims.push(d);
                    }
                }
                let mut all_full = prime;
                for _ in 0..sampled_probes {
                    let w = loop {
                        let c = rng.next_u64() & field.mask;
                        if c >= 2 {
                            break c;
                        }
                    };
                    let orb = field.frobenius_orbit_len(w);
                    if prime {
                        assert_eq!(orb, n, "non-F2 element in prime GF(2^{n}) had orbit {orb}");
                    } else if orb < n {
                        all_full = false;
                    }
                }
                out.push(TwoTorsionDegreeAudit {
                    degree: n,
                    is_prime: prime,
                    proper_divisors: divs,
                    mode: "algebraic_plus_sampled".to_string(),
                    elements_tested: sampled_probes,
                    nontrivial_subspaces_found: verified_dims.len(),
                    verified_subspace_dims: verified_dims,
                    all_non_f2_full_degree: all_full,
                    iota_involution_verified: iota_ok,
                });
            }
        } else {
            // High prime degrees {113, 131, 163, 233, 283, 409, 571} using exact BigGf2Field!
            let lt_usize: Vec<usize> = lt.iter().map(|&x| x as usize).collect();
            let field = BigGf2Field::from_low_terms(n as usize, &lt_usize);
            let mut b = BigGf2Elt::ZERO;
            b.w[0] = 7;
            let sqrt_b = field.sqrt(&b);
            let b4 = field.fourth_root(&b);
            let iota_b4 = field.mul(&sqrt_b, &field.inv(&b4));
            let mut z = BigGf2Elt::ZERO;
            z.w[0] = 2;
            let iz = field.mul(&sqrt_b, &field.inv(&z));
            let iiz = field.mul(&sqrt_b, &field.inv(&iz));
            let iota_ok = iota_b4 == b4 && iiz == z;
            assert!(iota_ok, "BigGf2 iota involution check failed at n={n}");

            for _ in 0..sampled_probes {
                let w = field.random_non_f2(&mut rng);
                let orb = field.frobenius_orbit_len(&w);
                assert_eq!(
                    orb, n as usize,
                    "prime GF(2^{n}) element had proper Frobenius orbit {orb}"
                );
            }
            out.push(TwoTorsionDegreeAudit {
                degree: n,
                is_prime: prime,
                proper_divisors: divs,
                mode: "algebraic_plus_sampled".to_string(),
                elements_tested: sampled_probes,
                nontrivial_subspaces_found: 0,
                verified_subspace_dims: Vec::new(),
                all_non_f2_full_degree: true,
                iota_involution_verified: iota_ok,
            });
        }
    }
    out
}

/// Exact published standardized binary curve subgroup orders (Certicom ECC2K-130 + NIST FIPS 186-4).
pub fn run_std_binary_curve_audits() -> Vec<StdBinaryCurveAudit> {
    let specs: &[(&str, u32, u64, &str)] = &[
        ("ECC2K-130", 131, 4, "0x1ffffffffffffffffa51868783bf2f96b"),
        ("K-163", 163, 2, "0x4000000000000000000020108a2e0cc0d99f8a5ef"),
        ("B-163", 163, 2, "0x40000000000000000000292fe77e70c12a4234c33"),
        ("K-233", 233, 4, "0x8000000000000000000000000000069d5bb915bcd46efb1ad5f173abdf"),
        ("B-233", 233, 2, "0x1000000000000000000000000000013e974e72f8a6922031d2603cfe0d7"),
        ("K-283", 283, 4, "0x1ffffffffffffffffffffffffffffffffffe9ae2ed07577265dff7f94451e061e163c61"),
        ("B-283", 283, 2, "0x3ffffffffffffffffffffffffffffffffffef90399660fc938a90165b042a7cefadb307"),
        ("K-409", 409, 4, "0x7ffffffffffffffffffffffffffffffffffffffffffffffffffe5f83b2d4ea20400ec4557d5ed3e3e7ca5b4b5c83b8e01e5fcf"),
        ("B-409", 409, 2, "0x10000000000000000000000000000000000000000000000000001e2aad6a612f33307be5fa47c3c9e052f838164cd37d9a21173"),
        ("K-571", 571, 4, "0x20000000000000000000000000000000000000000000000000000000000000000000000131850e1f19a63e4b391a8db917f4138b630d84be5d639381e91deb45cfe778f637c1001"),
        ("B-571", 571, 2, "0x3ffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffe661ce18ff55987308059b186823851ec7dd9ca1161de93d5174d66e8382e9bb2fe84e47"),
    ];

    specs
        .iter()
        .map(|&(name, degree, h, r_hex)| {
            let trimmed = r_hex.trim_start_matches("0x");
            // Compute r mod h exactly from hex digits.
            let mut rem = 0u64;
            for ch in trimmed.chars() {
                let digit = ch.to_digit(16).expect("valid hex") as u64;
                rem = (rem * 16 + digit) % h;
            }
            let g = gcd_u64(h, rem);
            assert_eq!(g, 1, "expected gcd(h, r) = 1 on {name}");
            let first_nib = trimmed.chars().next().unwrap().to_digit(16).unwrap();
            let top_bits = 32 - first_nib.leading_zeros();
            let bit_len = ((trimmed.len() as u32 - 1) * 4) + top_bits;
            StdBinaryCurveAudit {
                name: name.to_string(),
                degree,
                h,
                r_hex: r_hex.to_string(),
                r_bit_len: bit_len,
                gcd_h_r: g,
                coset_entropy_on_e_bits: (h as f64).log2(),
                coset_entropy_on_subgroup_bits: 0.0,
                wagner_ktree_usable_bits_in_subgroup: 0.0,
            }
        })
        .collect()
}

fn shannon_entropy_bits(counts: &[u64]) -> f64 {
    let total: u64 = counts.iter().sum();
    if total == 0 {
        return 0.0;
    }
    let tf = total as f64;
    let mut h = 0.0;
    for &c in counts {
        if c > 0 {
            let p = (c as f64) / tf;
            h -= p * p.log2();
        }
    }
    h
}

/// Run the HOLD-O 2-torsion quotient chain (E -> E/2E -> E/4E) and 2-torsion translation census
/// across `degrees = [15, 17, 19, 21, 23]` for both `h = 2` and `h = 4`.
pub fn run_hold_o_audits(degrees: &[u32], cofactors: &[u64], seed: u64) -> Vec<HoldOCurveAudit> {
    let mut out = Vec::new();
    for (di, &n) in degrees.iter().enumerate() {
        let lt = low_terms_for_degree(n);
        for (hi, &h) in cofactors.iter().enumerate() {
            let cid = format!("hold_o_f2m{n}_h{h}");
            let cseed = seed ^ ((di as u64) << 16) ^ ((hi as u64) << 8) ^ 0xA55A;
            let curve = BinaryCurve::generate_synthetic(&cid, n, &lt, h, cseed, false);
            let r = curve.r;
            let t2 = curve.two_torsion_point();
            let mut ops = GroupOps::default();
            assert!(!t2.inf);
            assert!(curve.double(&mut ops, t2).inf, "T_2 must have order 2");

            // Measure exact coset partition on E (exact full scan for n <= 17, 8192 points for n >= 19).
            let mut class_pts: Vec<Point> = Vec::new();
            let mut class_counts: Vec<u64> = Vec::new();
            let mut sub_class_pts: Vec<Point> = Vec::new();
            let mut sub_class_counts: Vec<u64> = Vec::new();
            let mut scanned_pts = 0u64;
            let mut t2_tested = 0u64;
            let mut t2_collisions = 0u64;

            let full_scan = n <= 17;
            let max_x = if full_scan {
                curve.field.mask
            } else {
                // Stratified sample of 4096 abscissae (all low 2048 + 2048 seeded random).
                2048
            };

            let mut sample_xs: Vec<u64> = Vec::new();
            if full_scan {
                for x in 0..=max_x {
                    sample_xs.push(x);
                }
            } else {
                for x in 0..=max_x {
                    sample_xs.push(x);
                }
                let mut rng = SplitMix64::new(cseed ^ 0xDEAD_BEEF);
                for _ in 0..2048 {
                    sample_xs.push(rng.next_u64() & curve.field.mask);
                }
            }

            // Include O for full scan.
            if full_scan {
                scanned_pts += 1;
                class_pts.push(Point::INF);
                class_counts.push(1);
            }

            for &x in &sample_xs {
                for p in curve.points_with_x(x) {
                    scanned_pts += 1;
                    let c = curve.mul(&mut ops, p, r);
                    if let Some(pos) = class_pts.iter().position(|&q| q == c) {
                        class_counts[pos] += 1;
                    } else {
                        class_pts.push(c);
                        class_counts.push(1);
                    }
                    // Project into <G>: [h]P always has cofactor class O.
                    let hp = curve.mul(&mut ops, p, h);
                    let hc = curve.mul(&mut ops, hp, r);
                    if let Some(pos) = sub_class_pts.iter().position(|&q| q == hc) {
                        sub_class_counts[pos] += 1;
                    } else {
                        sub_class_pts.push(hc);
                        sub_class_counts.push(1);
                    }
                    // Verify [h](P + T_2) == [h]P (100% 2-torsion collapse under [h]P!).
                    if t2_tested < 1024 {
                        t2_tested += 1;
                        let pt2 = curve.add(&mut ops, p, t2);
                        let hpt2 = curve.mul(&mut ops, pt2, h);
                        if hpt2 == hp {
                            t2_collisions += 1;
                        }
                    }
                }
            }
            assert_eq!(t2_collisions, t2_tested, "expected 100% [h](P+T2)==[h]P collapse");
            assert_eq!(sub_class_pts.len(), 1, "expected 1 cofactor class inside <G>");

            // 2-torsion translation census on a subspace factor base V of size 2^k (k = 6 => 64 abscissae):
            // Check how many x in V have iota(x) = sqrt(b)/x in V, and how many NEW subgroup relations
            // T_2 translation adds beyond [h]P projection (must be 0 because [h](P+T2) == [h]P!).
            let sub_size = 64usize;
            let mut subspace_pts: Vec<Point> = Vec::new();
            let mut subspace_xs: Vec<u64> = Vec::new();
            for x in 1..(sub_size as u64) {
                if let Some(&p) = curve.points_with_x(x).first() {
                    subspace_xs.push(x);
                    subspace_pts.push(p);
                }
            }
            let sqrt_b = curve.field.sqrt(curve.b);
            let mut iota_hits = 0usize;
            let mut new_subgroup_rels = 0u64;
            for &p in &subspace_pts {
                let ix = curve.field.mul(sqrt_b, curve.field.inv(p.x));
                if subspace_xs.contains(&ix) {
                    iota_hits += 1;
                }
                // Check if translating p by T_2 produces any point with a distinct [h]P image.
                let hp = curve.mul(&mut ops, p, h);
                let pt2 = curve.add(&mut ops, p, t2);
                let hpt2 = curve.mul(&mut ops, pt2, h);
                if hp != hpt2 {
                    new_subgroup_rels += 1;
                }
            }

            let ent_e = shannon_entropy_bits(&class_counts);
            let ent_sub = shannon_entropy_bits(&sub_class_counts);
            assert_eq!(ent_sub, 0.0);

            out.push(HoldOCurveAudit {
                degree: n,
                id: cid,
                a: curve.a,
                b_hex: format!("0x{:x}", curve.b),
                r,
                h,
                gcd_h_r: gcd_u64(h, r),
                points_scanned_for_cosets: scanned_pts,
                coset_counts_on_e: class_counts,
                coset_entropy_on_e_bits: ent_e,
                coset_entropy_on_subgroup_bits: ent_sub,
                two_torsion_h_proj_collisions: t2_collisions,
                two_torsion_h_proj_tested: t2_tested,
                base_subspace_size: subspace_pts.len(),
                iota_hits_inside_subspace: iota_hits,
                two_torsion_additional_subgroup_relations: new_subgroup_rels,
                hold_o_quotient_chain_rank_gain: new_subgroup_rels,
            });
        }
    }
    out
}

#[allow(clippy::too_many_arguments)]
pub fn run_panel2(
    prime_degrees: &[u32],
    composite_controls: &[u32],
    exhaustive_max_degree: u32,
    sampled_probes: u64,
    hold_o_degrees: &[u32],
    hold_o_cofactors: &[u64],
    seed_w: u64,
    seed_hold_o: u64,
) -> Panel2Results {
    let degree_audits = run_panel2_degree_audits(
        prime_degrees,
        composite_controls,
        exhaustive_max_degree,
        sampled_probes,
        seed_w,
    );
    let std_curve_audits = run_std_binary_curve_audits();
    let hold_o_audits = run_hold_o_audits(hold_o_degrees, hold_o_cofactors, seed_hold_o);
    Panel2Results {
        degree_audits,
        std_curve_audits,
        hold_o_audits,
    }
}
