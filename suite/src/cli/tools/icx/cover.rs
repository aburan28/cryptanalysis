//! `icx cover`: covers `C → E` of a supplied elliptic curve, by genus.
//! Engine: [`crate::cryptanalysis::cover_search`]. Constructs and verifies;
//! never solves a logarithm, never claims a speed (`[pcc:unverified]`).

use clap::Args;
use serde_json::{json, Value};

use crate::cryptanalysis::cover_search::{
    binary_ghs_screen, search, EllipticInput, Mode, SearchOptions, DEFAULT_COUNT_WORK,
};

#[derive(Args, Clone, Debug)]
pub struct CoverArgs {
    /// Characteristic p (odd, at least 5) of the field F_{p^k}; 2 for the binary screen.
    #[arg(long)]
    p: u64,
    /// Extension degree k (field F_{p^k}; q = p^k must be below 2^64).
    #[arg(long, default_value_t = 1)]
    k: u32,
    /// Short Weierstrass y² = x³ + a x + b: a as an element index (base-p digits on an extension).
    #[arg(long, conflicts_with = "cubic")]
    a: Option<u64>,
    /// Short Weierstrass b.
    #[arg(long, conflicts_with = "cubic")]
    b: Option<u64>,
    /// General monic cubic y² = x³ + c2 x² + c1 x + c0, as `c0,c1,c2` element indices.
    #[arg(long)]
    cubic: Option<String>,
    /// Largest genus to report.
    #[arg(long, default_value_t = 9)]
    genus_max: u32,
    /// Families: same-field, descent, all.
    #[arg(long, default_value = "all")]
    mode: String,
    /// Stop the same-field enumeration at the first genus found.
    #[arg(long)]
    first: bool,
    /// Translations x -> x + s to try per tower (Hess variation); 0 for none.
    #[arg(long, default_value_t = 0)]
    shifts: u64,
    /// Möbius x-function candidates per tower and curve (Hess variation over
    /// PGL2 cocycles, quartic base models included); 0 for none.
    #[arg(long, default_value_t = 0)]
    mobius: usize,
    /// Isogeny walk: largest prime degree (2, 3, 5 or 7); 0 for none.
    #[arg(long, default_value_t = 0)]
    isogeny_max_prime: u32,
    /// Isogeny walk depth (breadth first from the input curve).
    #[arg(long, default_value_t = 1)]
    isogeny_depth: u32,
    /// Point-counting work cap for the L-polynomial checks (0 skips them).
    #[arg(long, default_value_t = DEFAULT_COUNT_WORK)]
    max_count_work: u128,
    /// Binary screen (with --p 2): extension degree N of F_{2^N}.
    #[arg(long)]
    binary_n: Option<u32>,
    /// Binary screen: bit positions of the modulus terms below z^N, e.g. 0,1,3,4.
    #[arg(long, value_delimiter = ',')]
    binary_irr: Option<Vec<u32>>,
    /// Binary screen: a of y² + xy = x³ + a x² + b, hex.
    #[arg(long)]
    a_hex: Option<String>,
    /// Binary screen: b, hex.
    #[arg(long)]
    b_hex: Option<String>,
}

pub fn run(args: &CoverArgs) -> Result<Value, String> {
    let binary_flags = args.binary_n.is_some()
        || args.binary_irr.is_some()
        || args.a_hex.is_some()
        || args.b_hex.is_some();
    if args.p == 2 {
        if args.a.is_some() || args.b.is_some() || args.cubic.is_some() || args.k != 1 {
            return Err(
                "--p 2 is the binary screen: it takes --binary-n, --binary-irr, --a-hex, --b-hex only"
                    .into(),
            );
        }
        let n = args.binary_n.ok_or("--binary-n is required with --p 2")?;
        let irr = args
            .binary_irr
            .as_deref()
            .ok_or("--binary-irr is required with --p 2")?;
        let a = args
            .a_hex
            .as_deref()
            .ok_or("--a-hex is required with --p 2")?;
        let b = args
            .b_hex
            .as_deref()
            .ok_or("--b-hex is required with --p 2")?;
        let rows = binary_ghs_screen(n, irr, a, b).map_err(|e| e.to_string())?;
        return Ok(json!({
            "schema_version": 1,
            "operation": "cover",
            "status": "complete",
            "family": "binary_artin_schreier_ghs_screen",
            "field": format!("F_2^{n}"),
            "rows": rows,
            "notes": [
                "magic number and genus per tower N = n*l; candidates only",
                "no model constructed; MMT descent condition (8) not checked here",
            ],
        }));
    }
    if binary_flags {
        return Err("--binary-n, --binary-irr, --a-hex and --b-hex need --p 2".into());
    }
    let e = match (&args.cubic, args.a, args.b) {
        (Some(c), _, _) => {
            let parts: Vec<u64> = c
                .split(',')
                .map(|t| t.trim().parse::<u64>().map_err(|e| format!("--cubic: {e}")))
                .collect::<Result<_, _>>()?;
            let [c0, c1, c2] = parts[..] else {
                return Err("--cubic needs exactly three values c0,c1,c2".into());
            };
            EllipticInput::from_cubic(args.p, args.k, &[c0, c1, c2])
        }
        (None, Some(a), Some(b)) => EllipticInput::new(args.p, args.k, a, b),
        _ => return Err("give --a and --b, or --cubic c0,c1,c2".into()),
    }
    .map_err(|e| e.to_string())?;
    let mode = match args.mode.as_str() {
        "same-field" => Mode::SameField,
        "descent" => Mode::Descent,
        "all" => Mode::All,
        other => {
            return Err(format!(
                "unknown --mode {other}; same-field, descent or all"
            ))
        }
    };
    let report = search(
        &e,
        SearchOptions {
            genus_max: args.genus_max,
            mode,
            first_only: args.first,
            shifts: args.shifts,
            mobius: args.mobius,
            isogeny_max_prime: args.isogeny_max_prime,
            isogeny_depth: args.isogeny_depth,
            max_work: args.max_count_work,
        },
    )
    .map_err(|e| e.to_string())?;
    let mut v = serde_json::to_value(&report).map_err(|e| e.to_string())?;
    v["schema_version"] = json!(1);
    v["operation"] = json!("cover");
    v["status"] = json!("complete");
    Ok(v)
}

/// Human-readable summary.
pub fn display(report: &Value) {
    if let Some(rows) = report["rows"].as_array() {
        println!("binary GHS screen over {}", report["field"]);
        println!(
            "{:>4} {:>4} {:>6} {:>10} type-I",
            "n", "l", "magic", "genus"
        );
        for r in rows {
            println!(
                "{:>4} {:>4} {:>6} {:>10} {}",
                r["n"], r["l"], r["magic_number"], r["genus"], r["type_i"]
            );
        }
        return;
    }
    println!(
        "covers of y^2 = F(x) over {}, F = {:?}, genus <= {}",
        report["field"], report["cubic"], report["genus_max"]
    );
    if let Some(ds) = report["descents"].as_array() {
        for d in ds {
            println!(
                "descent n={} : m={} r={} genus={} hyperelliptic={} kani_rosen_ok={} res_e_divides={} L_fq_divisible={} L_fq_lift_ok={} x={} path_len={} gap_bits={:.2}",
                d["n"],
                d["magic_number"],
                d["branch_points"],
                d["genus"],
                d["hyperelliptic"],
                d["kani_rosen_consistent"],
                d["res_e_divides"],
                d["res_e_divides_fq"],
                d["l_poly_k_consistent"],
                d["x_function"],
                d["isogeny_path"].as_array().map_or(0, |a| a.len()),
                d["ledger"]["gap_bits"].as_f64().unwrap_or(f64::NAN)
            );
            if let Some(l) = d["l_poly_c_over_fq"].as_array() {
                println!(
                    "    L_{{C/F_q}} = {l:?}  #Jac(C)(F_q) = {}",
                    d["jac_order_fq"]
                );
            }
        }
    }
    if let Some(ms) = report["mobius_rows"].as_array() {
        for pair in ms {
            let rows = pair[1].as_array().map_or(0, |a| a.len());
            let best = pair[1]
                .as_array()
                .and_then(|a| a.iter().filter_map(|r| r["genus"].as_u64()).min());
            println!(
                "mobius n={} : {} x-functions tried, lowest genus {:?}",
                pair[0], rows, best
            );
        }
    }
    if let Some(is) = report["isogeny_rows"].as_array() {
        for pair in is {
            let rows = pair[1].as_array().map_or(0, |a| a.len());
            let best = pair[1]
                .as_array()
                .and_then(|a| a.iter().filter_map(|r| r["genus"].as_u64()).min());
            println!(
                "isogenies n={} : {} curves visited, lowest Weierstrass-x genus {:?}",
                pair[0], rows, best
            );
        }
    }
    if let Some(out) = report["descents_outside_bound"].as_array() {
        for pair in out {
            println!("descent n={} : genus {} outside bound", pair[0], pair[1]);
        }
    }
    if let Some(cs) = report["pullbacks"].as_array() {
        for c in cs {
            println!(
                "same-field genus={} degree={} (d={}, e={}) rhs_deg={} points_ok={}/{} L_E|L_C={} gap_bits={:.2}",
                c["genus"],
                c["degree"],
                c["d"],
                c["e"],
                c["rhs"].as_array().map_or(0, |a| a.len().saturating_sub(1)),
                c["sampled_points_checked"]
                    .as_u64()
                    .unwrap_or(0)
                    .saturating_sub(c["sampled_points_failed"].as_u64().unwrap_or(0)),
                c["sampled_points_checked"],
                c["l_e_divides_l_c"],
                c["ledger"]["gap_bits"].as_f64().unwrap_or(f64::NAN)
            );
        }
    }
    println!("first genus found: {}", report["first_found_genus"]);
}
