//! Panel 2: Exact r +- 1 smooth-divisor census & priced auxiliary-supply frontier
//! on 8 deployed curves (secp256k1, P-256, P-384, P-521, Curve25519, Ed448, BLS12-381, BN254),
//! plus field-prime rejection and planted/inert controls per H-AUXIN-6db354.

use crate::bigint::BigUint;

#[derive(Clone, Debug)]
pub struct DeployedCurveSpec {
    pub id: &'static str,
    pub stratum: &'static str,
    pub r_dec: &'static str,
    pub field_p_dec: &'static str,
    pub rm1_primes: &'static [(&'static str, u32)],
    pub rm1_cofactor: &'static str,
    pub rp1_primes: &'static [(&'static str, u32)],
    pub rp1_cofactor: &'static str,
}

#[derive(Clone, Debug)]
pub struct BranchVerification {
    pub branch: &'static str,
    pub status: &'static str, // "EXACT" or "BOUND"
    pub product_ok: bool,
    pub all_factors_prime_mr40: bool,
    pub cofactor_bits: u32,
    pub cofactor_is_composite: bool,
    pub num_certified_divisors: usize,
    pub pocklington_certified_count: usize,
    pub total_prime_factors: usize,
}

#[derive(Clone, Debug)]
pub struct SupplyFrontierRow {
    pub curve_id: &'static str,
    pub stratum: &'static str,
    pub r_bits: u32,
    pub r_log2: f64,
    pub cold_rho_bits: f64,
    pub dmax_label: &'static str,
    pub dmax_log2: u32, // 0 for D_max=1, 999 for unbounded
    // Typed r - 1 branch (Cheon Thm 1: 1 aux power [x^d]P, d <= D_max, cost sqrt((r-1)/d) + sqrt(d))
    pub rm1_status: &'static str,
    pub rm1_best_d_dec: String,
    pub rm1_best_d_log2: f64,
    pub rm1_e_bits: f64,
    pub rm1_exponent: f64,
    pub rm1_gain_bits: f64,
    pub rm1_analytic_floor_bits: f64,
    // Typed r + 1 branch (Cheon Thm 2: 2d consecutive powers, 2d <= D_max, cost sqrt((r+1)/d) + d)
    pub rp1_status: &'static str,
    pub rp1_best_d_dec: String,
    pub rp1_best_d_log2: f64,
    pub rp1_e_bits: f64,
    pub rp1_exponent: f64,
    pub rp1_gain_bits: f64,
    pub rp1_analytic_floor_bits: f64,
    // Combined best certified frontier across both branches
    pub best_branch: &'static str,
    pub frontier_e_bits: f64,
    pub frontier_gain_bits: f64,
    pub protocol_supply_note: &'static str,
}

#[derive(Clone, Debug)]
pub struct DeployedCensusResult {
    pub curve_id: &'static str,
    pub stratum: &'static str,
    pub r_bits: u32,
    pub r_prime_mr40: bool,
    pub r_distinct_from_field_p: bool,
    pub rm1_verify: BranchVerification,
    pub rp1_verify: BranchVerification,
    pub frontier_rows: Vec<SupplyFrontierRow>,
}

#[derive(Clone, Debug)]
pub struct Panel2Controls {
    pub field_prime_curve25519_rejected: bool,
    pub field_prime_secp256k1_rejected: bool,
    pub planted_rm1_exact_pass: bool,
    pub planted_rp1_exact_pass: bool,
    pub inert_safe_prime_pass: bool,
}

pub fn deployed_curve_specs() -> Vec<DeployedCurveSpec> {
    vec![
        DeployedCurveSpec {
            id: "secp256k1",
            stratum: "non_pairing",
            r_dec: "115792089237316195423570985008687907852837564279074904382605163141518161494337",
            field_p_dec: "115792089237316195423570985008687907853269984665640564039457584007908834671663",
            rm1_primes: &[
                ("2", 6),
                ("3", 1),
                ("149", 1),
                ("631", 1),
                ("107361793816595537", 1),
                ("174723607534414371449", 1),
                ("341948486974166000522343609283189", 1),
            ],
            rm1_cofactor: "1",
            rp1_primes: &[
                ("2", 1),
                ("13", 1),
                ("83", 1),
                ("45751", 1),
                ("509879", 1),
                ("2300168931843757888934889794142140465088020300168077349902139959", 1),
            ],
            rp1_cofactor: "1",
        },
        DeployedCurveSpec {
            id: "P-256",
            stratum: "non_pairing",
            r_dec: "115792089210356248762697446949407573529996955224135760342422259061068512044369",
            field_p_dec: "115792089210356248762697446949407573530086143415290314195533631308867097853951",
            rm1_primes: &[
                ("2", 4),
                ("3", 1),
                ("71", 1),
                ("131", 1),
                ("373", 1),
                ("3407", 1),
                ("17449", 1),
                ("38189", 1),
                ("187019741", 1),
                ("622491383", 1),
                ("1002328039319", 1),
                ("2624747550333869278416773953", 1),
            ],
            rm1_cofactor: "1",
            rp1_primes: &[
                ("2", 1),
                ("5", 1),
                ("1879", 1),
                ("176337611", 1),
                ("34946779280882916835155272231706129710560967816144871596921775673", 1),
            ],
            rp1_cofactor: "1",
        },
        DeployedCurveSpec {
            id: "P-384",
            stratum: "non_pairing",
            r_dec: "39402006196394479212279040100143613805079739270465446667946905279627659399113263569398956308152294913554433653942643",
            field_p_dec: "39402006196394479212279040100143613805079739270465446667948293404245721771496870329047266088258938001861606973112319",
            rm1_primes: &[("2", 1), ("3", 2), ("7", 2), ("13", 1)],
            rm1_cofactor: "3436421262549666772394822963556917303774615320989486016740528979559363282671660872963453367185792335038761002437",
            rp1_primes: &[
                ("2", 2),
                ("83", 1),
                ("181", 1),
                ("421", 1),
                ("277911214850224421", 1),
            ],
            rp1_cofactor: "5604198478512419354677156666059115364625787320227346140016575032661479522326785738708210027",
        },
        DeployedCurveSpec {
            id: "P-521",
            stratum: "non_pairing",
            r_dec: "6864797660130609714981900799081393217269435300143305409394463459185543183397655394245057746333217197532963996371363321113864768612440380340372808892707005449",
            field_p_dec: "6864797660130609714981900799081393217269435300143305409394463459185543183397656052122559640661454554977296311391480858037121987999716643812574028291115057151",
            rm1_primes: &[("2", 3), ("7", 1), ("11", 1), ("1283", 1), ("1458105463", 1)],
            rm1_cofactor: "5957052605541718624294970140523539941935087763382536356821169828042397512981165785810838702647083335990826795427725898030721345295869362317857",
            rp1_primes: &[("2", 1), ("3", 2), ("5", 2), ("22193543", 1)],
            rp1_cofactor: "687366857621667478787952053249741574461989066934498862463882045851058089122553988312432208706751348307124383617279366256699554321567051215489198707",
        },
        DeployedCurveSpec {
            id: "Curve25519",
            stratum: "non_pairing",
            r_dec: "7237005577332262213973186563042994240857116359379907606001950938285454250989",
            field_p_dec: "57896044618658097711785492504343953926634992332820282019728792003956564819949",
            rm1_primes: &[("2", 2), ("3", 1), ("11", 1)],
            rm1_cofactor: "54825799828274713742221110326083289703463002722575057621226901047617077659",
            rp1_primes: &[
                ("2", 1),
                ("5", 1),
                ("7", 1),
                ("103", 1),
                ("684245902131068969", 1),
                ("1466936914520620440380580414586728830413895967152734051", 1),
            ],
            rp1_cofactor: "1",
        },
        DeployedCurveSpec {
            id: "Ed448",
            stratum: "non_pairing",
            r_dec: "181709681073901722637330951972001133588410340171829515070372549795146003961539585716195755291692375963310293709091662304773755859649779",
            field_p_dec: "726838724295606890549323807888004534353641360687318060281490199180612328166730772686396383698676545930088884461843637361053498018365439",
            rm1_primes: &[
                ("2", 1),
                ("3", 1),
                ("19", 2),
                ("97", 1),
                ("227393", 1),
                ("3009341", 1),
                ("342682509629", 1),
            ],
            // Computed exactly: (r_Ed448 - 1) / (2 * 3 * 19^2 * 97 * 227393 * 3009341 * 342682509629)
            rm1_cofactor: "3688140416305307995769073315462394279100278042958032316418707126475501069380589216420060190617050096715107",
            rp1_primes: &[("2", 2), ("5", 1)],
            rp1_cofactor: "9085484053695086131866547598600056679420517008591475753518627489757300198076979285809787764584618798165514685454583115238687792982489",
        },
        DeployedCurveSpec {
            id: "BLS12-381",
            stratum: "pairing_friendly",
            r_dec: "52435875175126190479447740508185965837690552500527637822603658699938581184513",
            field_p_dec: "4002409555221667393417789825735904156556882819939007885332058136124031650490837864442687629129015664037894272559787",
            rm1_primes: &[
                ("2", 32),
                ("3", 1),
                ("11", 1),
                ("19", 1),
                ("10177", 1),
                ("125527", 1),
                ("859267", 1),
                ("906349", 2),
                ("2508409", 1),
                ("2529403", 1),
                ("52437899", 1),
                ("254760293", 2),
            ],
            rm1_cofactor: "1",
            rp1_primes: &[
                ("2", 1),
                ("2437", 1),
                ("242243", 1),
                ("1984995656740465093", 1),
                ("22373410911237213578226880503618900378439652157539", 1),
            ],
            rp1_cofactor: "1",
        },
        DeployedCurveSpec {
            id: "BN254",
            stratum: "pairing_friendly",
            r_dec: "21888242871839275222246405745257275088548364400416034343698204186575808495617",
            field_p_dec: "21888242871839275222246405745257275088696311157297823662689037894645226208583",
            rm1_primes: &[
                ("2", 28),
                ("3", 2),
                ("13", 1),
                ("29", 1),
                ("983", 1),
                ("11003", 1),
                ("237073", 1),
                ("405928799", 1),
                ("1670836401704629", 1),
                ("13818364434197438864469338081", 1),
            ],
            rm1_cofactor: "1",
            rp1_primes: &[
                ("2", 1),
                ("7", 1),
                ("19", 1),
                ("37", 1),
                ("179", 1),
                ("269", 1),
                ("613", 1),
                ("31567", 1),
                ("346501", 1),
                ("6076493", 1),
                ("6248149", 1),
                ("72844297", 1),
                ("31413782312933", 1),
                ("79287328374952431757", 1),
            ],
            rp1_cofactor: "1",
        },
    ]
}

fn log2_sum_exp2(a: f64, b: f64) -> f64 {
    let hi = a.max(b);
    let lo = a.min(b);
    hi + (1.0 + (lo - hi).exp2()).log2()
}

/// Cheon r - 1 step cost in log2: log2(sqrt((r-1)/d) + sqrt(d)).
fn cost_rm1_log2(rm1_log2: f64, d_log2: f64) -> f64 {
    log2_sum_exp2(0.5 * (rm1_log2 - d_log2), 0.5 * d_log2)
}

/// Cheon r + 1 typed step cost in log2: log2(sqrt((r+1)/d) + d), linear in d (Cheon Thm 2).
fn cost_rp1_log2(rp1_log2: f64, d_log2: f64) -> f64 {
    log2_sum_exp2(0.5 * (rp1_log2 - d_log2), d_log2)
}

fn enumerate_divisors(prime_powers: &[(BigUint, u32)]) -> Vec<BigUint> {
    let mut divs = vec![BigUint::one()];
    for (p, e) in prime_powers {
        let cur_len = divs.len();
        let mut pk = p.clone();
        for _ in 1..=*e {
            for i in 0..cur_len {
                divs.push(divs[i].mul(&pk));
            }
            pk = pk.mul(p);
        }
    }
    divs
}

/// Verify that candidate `r_cand` is NOT a known field prime and is prime.
pub fn validate_curve_order(r_cand: &BigUint, field_primes: &[BigUint]) -> bool {
    if field_primes.iter().any(|fp| fp == r_cand) {
        return false;
    }
    r_cand.is_probable_prime_mr40()
}

fn verify_branch(
    branch: &'static str,
    target_val: &BigUint,
    prime_specs: &[(&'static str, u32)],
    cofactor_dec: &'static str,
) -> (BranchVerification, Vec<(BigUint, u32)>, Vec<BigUint>) {
    let mut prime_powers = Vec::with_capacity(prime_specs.len());
    let mut prod = BigUint::one();
    let mut all_prime = true;
    let mut pock_count = 0usize;

    for &(p_str, exp) in prime_specs {
        let p = BigUint::from_dec(p_str).expect("valid prime decimal");
        if !p.is_probable_prime_mr40() {
            all_prime = false;
        }
        // Small primes <= 2^40 can be Pocklington-certified via exact u64 factoring of p - 1
        if p.bit_len() <= 40 {
            let pv: u64 = p_str.parse().unwrap_or(0);
            if pv > 2 {
                let p_m1_facs: Vec<(BigUint, u32)> = crate::ec::factor_u64(pv - 1)
                    .into_iter()
                    .map(|(q, e)| (BigUint::from_u64(q), e))
                    .collect();
                if p.pocklington_verify(&p_m1_facs).is_some() {
                    pock_count += 1;
                }
            } else if pv == 2 {
                pock_count += 1;
            }
        }
        prod = prod.mul(&p.pow_u32(exp));
        prime_powers.push((p, exp));
    }

    let cof = BigUint::from_dec(cofactor_dec).expect("valid cofactor decimal");
    let full_prod = prod.mul(&cof);
    let product_ok = &full_prod == target_val;
    let status = if cof.is_one() { "EXACT" } else { "BOUND" };
    let cofactor_is_composite = !cof.is_one() && !cof.is_probable_prime_mr40();
    let divs = enumerate_divisors(&prime_powers);

    (
        BranchVerification {
            branch,
            status,
            product_ok,
            all_factors_prime_mr40: all_prime,
            cofactor_bits: if cof.is_one() { 0 } else { cof.bit_len() },
            cofactor_is_composite,
            num_certified_divisors: divs.len(),
            pocklington_certified_count: pock_count,
            total_prime_factors: prime_powers.len(),
        },
        prime_powers,
        divs,
    )
}

pub fn run_deployed_census() -> (Vec<DeployedCensusResult>, Panel2Controls) {
    let specs = deployed_curve_specs();
    let all_field_primes: Vec<BigUint> = specs
        .iter()
        .map(|s| BigUint::from_dec(s.field_p_dec).expect("valid field prime"))
        .collect();

    let supply_caps: [(&'static str, u32, &'static str); 8] = [
        ("1", 0, "Cold plain ECDLP / ECDSA / EdDSA / X25519 / X448 (zero auxiliary inputs)"),
        ("2^10", 10, "Small protocol query budget (<= 1,024 sequential powers)"),
        ("2^20", 20, "Typical VRF / q-SDH / small KZG SRS (<= 2^20 powers)"),
        ("2^30", 30, "Large KZG Powers-of-Tau SRS ceremony (<= 2^30 powers, toxic waste tau)"),
        ("2^40", 40, "Extreme hypothetical supply cap (2^40 powers; exceeds deployed ceremonies)"),
        ("2^60", 60, "Unrealistic hypothetical supply cap (2^60 powers)"),
        ("2^80", 80, "Asymptotic-stress hypothetical supply cap (2^80 powers)"),
        ("unbounded", 999, "Unbounded oracle supply (theoretical divisor-lattice minimum)"),
    ];

    let mut results = Vec::with_capacity(specs.len());
    for spec in &specs {
        let r = BigUint::from_dec(spec.r_dec).expect("valid r");
        let fp = BigUint::from_dec(spec.field_p_dec).expect("valid field p");
        let r_prime = r.is_probable_prime_mr40();
        let r_distinct = r != fp && validate_curve_order(&r, &all_field_primes);
        let r_bits = r.bit_len();
        let r_log2 = r.to_f64_log2();
        let cold_rho_bits = 0.5 * r_log2;

        let rm1 = r.sub_u64(1);
        let rp1 = r.add_u64(1);
        let rm1_log2 = rm1.to_f64_log2();
        let rp1_log2 = rp1.to_f64_log2();

        let (rm1_v, _, rm1_divs) =
            verify_branch("r-1", &rm1, spec.rm1_primes, spec.rm1_cofactor);
        let (rp1_v, _, rp1_divs) =
            verify_branch("r+1", &rp1, spec.rp1_primes, spec.rp1_cofactor);

        let mut rows = Vec::with_capacity(supply_caps.len());
        for &(label, cap_log2, note) in &supply_caps {
            let cap_big = if cap_log2 == 999 {
                None
            } else {
                Some(BigUint::pow2(cap_log2))
            };

            // Optimize r - 1 over certified divisors d <= D_max
            let mut best_rm1_d = BigUint::one();
            let mut best_rm1_bits = cold_rho_bits;
            if cap_log2 > 0 {
                // Evaluate d = 1 first
                best_rm1_bits = cost_rm1_log2(rm1_log2, 0.0).min(cold_rho_bits);
                for d in &rm1_divs {
                    if let Some(ref cap) = cap_big {
                        if d > cap {
                            continue;
                        }
                    }
                    let dl = d.to_f64_log2();
                    let c_bits = cost_rm1_log2(rm1_log2, dl);
                    if c_bits < best_rm1_bits {
                        best_rm1_bits = c_bits;
                        best_rm1_d = d.clone();
                    }
                }
            }
            let rm1_d_log2 = best_rm1_d.to_f64_log2();
            let rm1_gain = (cold_rho_bits - best_rm1_bits).max(0.0);

            // Analytic floor for r - 1 under cap D_max (relevant for BOUND branches)
            let rm1_floor = if cap_log2 == 0 {
                cold_rho_bits
            } else if rm1_v.status == "EXACT" {
                best_rm1_bits
            } else {
                let d_opt = (cap_log2 as f64).min(0.5 * rm1_log2);
                cost_rm1_log2(rm1_log2, d_opt)
            };

            // Optimize r + 1 over certified divisors with Cheon Thm 2 supply 2d <= D_max
            let mut best_rp1_d = BigUint::one();
            let mut best_rp1_bits = cold_rho_bits;
            if cap_log2 > 0 {
                let half_cap = cap_big.as_ref().map(|cb| cb.shr(1));
                for d in &rp1_divs {
                    if let Some(ref hc) = half_cap {
                        if d > hc {
                            continue;
                        }
                    }
                    let dl = d.to_f64_log2();
                    let c_bits = cost_rp1_log2(rp1_log2, dl);
                    assert!(c_bits >= dl - 1e-9, "r+1 cost must satisfy C_plus >= d");
                    if c_bits < best_rp1_bits {
                        best_rp1_bits = c_bits;
                        best_rp1_d = d.clone();
                    }
                }
            }
            let rp1_d_log2 = best_rp1_d.to_f64_log2();
            let rp1_gain = (cold_rho_bits - best_rp1_bits).max(0.0);

            let rp1_floor = if cap_log2 == 0 {
                cold_rho_bits
            } else if rp1_v.status == "EXACT" {
                best_rp1_bits
            } else {
                let d_opt = ((cap_log2 as f64) - 1.0).max(0.0).min((rp1_log2 - 2.0) / 3.0);
                cost_rp1_log2(rp1_log2, d_opt).min(cold_rho_bits)
            };

            let (best_branch, frontier_bits) = if cap_log2 == 0 {
                ("cold_none", cold_rho_bits)
            } else if best_rm1_bits <= best_rp1_bits {
                ("r-1", best_rm1_bits)
            } else {
                ("r+1", best_rp1_bits)
            };
            let frontier_gain = (cold_rho_bits - frontier_bits).max(0.0);

            rows.push(SupplyFrontierRow {
                curve_id: spec.id,
                stratum: spec.stratum,
                r_bits,
                r_log2,
                cold_rho_bits,
                dmax_label: label,
                dmax_log2: cap_log2,
                rm1_status: rm1_v.status,
                rm1_best_d_dec: best_rm1_d.to_dec(),
                rm1_best_d_log2: rm1_d_log2,
                rm1_e_bits: best_rm1_bits,
                rm1_exponent: best_rm1_bits / r_log2,
                rm1_gain_bits: rm1_gain,
                rm1_analytic_floor_bits: rm1_floor,
                rp1_status: rp1_v.status,
                rp1_best_d_dec: best_rp1_d.to_dec(),
                rp1_best_d_log2: rp1_d_log2,
                rp1_e_bits: best_rp1_bits,
                rp1_exponent: best_rp1_bits / r_log2,
                rp1_gain_bits: rp1_gain,
                rp1_analytic_floor_bits: rp1_floor,
                best_branch,
                frontier_e_bits: frontier_bits,
                frontier_gain_bits: frontier_gain,
                protocol_supply_note: note,
            });
        }

        results.push(DeployedCensusResult {
            curve_id: spec.id,
            stratum: spec.stratum,
            r_bits,
            r_prime_mr40: r_prime,
            r_distinct_from_field_p: r_distinct,
            rm1_verify: rm1_v,
            rp1_verify: rp1_v,
            frontier_rows: rows,
        });
    }

    // Negative controls: field primes must be rejected before any factoring
    let fp_c25519 = BigUint::from_dec(
        "57896044618658097711785492504343953926634992332820282019728792003956564819949",
    )
    .unwrap();
    let fp_secp = BigUint::from_dec(
        "115792089237316195423570985008687907853269984665640564039457584007908834671663",
    )
    .unwrap();
    let field_prime_curve25519_rejected = !validate_curve_order(&fp_c25519, &all_field_primes);
    let field_prime_secp256k1_rejected = !validate_curve_order(&fp_secp, &all_field_primes);

    // Planted positive & inert controls on 40-bit Panel 1 primes
    // 1) Planted r-1: r = 922024083457, d = 65536*729 = 47775744 (~ r^0.64), d_opt = 65536*27 = 1769472 ~ r^0.52
    let r_pm1 = BigUint::from_u64(922_024_083_457);
    let rm1_facs = crate::ec::factor_u64(922_024_083_456);
    let rm1_divs = enumerate_divisors(
        &rm1_facs
            .iter()
            .map(|&(p, e)| (BigUint::from_u64(p), e))
            .collect::<Vec<_>>(),
    );
    let mut best_pm1_e = 1.0f64;
    let r_pm1_log2 = r_pm1.to_f64_log2();
    for d in &rm1_divs {
        let e = cost_rm1_log2(r_pm1.sub_u64(1).to_f64_log2(), d.to_f64_log2()) / r_pm1_log2;
        if e < best_pm1_e {
            best_pm1_e = e;
        }
    }
    let planted_rm1_exact_pass = (best_pm1_e - 0.25).abs() < 0.04;

    // 2) Planted r+1: r = 989666844671, 4096 | (r+1)
    let r_pp1 = BigUint::from_u64(989_666_844_671);
    let rp1_facs = crate::ec::factor_u64(989_666_844_672);
    let rp1_divs = enumerate_divisors(
        &rp1_facs
            .iter()
            .map(|&(p, e)| (BigUint::from_u64(p), e))
            .collect::<Vec<_>>(),
    );
    let mut best_pp1_e = 1.0f64;
    let r_pp1_log2 = r_pp1.to_f64_log2();
    for d in &rp1_divs {
        let e = cost_rp1_log2(r_pp1.add_u64(1).to_f64_log2(), d.to_f64_log2()) / r_pp1_log2;
        if e < best_pp1_e {
            best_pp1_e = e;
        }
    }
    let planted_rp1_exact_pass = (best_pp1_e - 0.3333).abs() < 0.04;

    // 3) Inert safe-prime control: r = 989676729143 = 2 * 494838364571 + 1 (r-1 has only {1, 2, q, 2q})
    let r_safe = BigUint::from_u64(989_676_729_143);
    let safe_facs = crate::ec::factor_u64(989_676_729_142);
    let safe_divs = enumerate_divisors(
        &safe_facs
            .iter()
            .map(|&(p, e)| (BigUint::from_u64(p), e))
            .collect::<Vec<_>>(),
    );
    let mut best_safe_e = 1.0f64;
    let r_safe_log2 = r_safe.to_f64_log2();
    for d in &safe_divs {
        let e = cost_rm1_log2(r_safe.sub_u64(1).to_f64_log2(), d.to_f64_log2()) / r_safe_log2;
        if e < best_safe_e {
            best_safe_e = e;
        }
    }
    let inert_safe_prime_pass = safe_divs.len() == 4 && best_safe_e > 0.48;

    let controls = Panel2Controls {
        field_prime_curve25519_rejected,
        field_prime_secp256k1_rejected,
        planted_rm1_exact_pass,
        planted_rp1_exact_pass,
        inert_safe_prime_pass,
    };

    (results, controls)
}
