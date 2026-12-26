//! `icx isogeny-class`: the horizontal ℓ-isogeny class of a prime-field
//! curve, with every neighbour verified, the ECDLP instance transported,
//! the model census of every curve, the exact pullback-yield identity
//! checked target by target, and the `ic bench --prime-curve` commands
//! that measure matched index calculus on every curve of the class.
//!
//! Instrument for the owner's question of 2026-12-12 (workspace note
//! `isogeny-factor-base-yield-20261212`, PR #733): do horizontal
//! isogenies of the P-256-shaped toy ladder, S59, or a curve over the
//! Goldilocks prime reach a curve with an easier degree or arithmetic for
//! an index-calculus factor base?  This command computes, it does not
//! judge: every number it prints is `[pcc:unverified]` until a claim
//! record says otherwise.
use crate::cryptanalysis::isogeny_class_ic as ici;
use clap::Args;
use serde_json::{json, Value};

#[derive(Args, Debug, Clone)]
pub struct IsogenyClassArgs {
    /// Explicit curve `P,A,B,N[,GX,GY]` (`N` the group order; checked).
    #[arg(long, conflicts_with_all = ["p256_toy", "a_minus_3_over"])]
    curve: Option<String>,
    /// The P-256-shaped toy curve at this many bits (largest `p ≡ 3 mod 4`
    /// below `2^bits`, `a = −3`, smallest `b` with prime order).
    #[arg(long)]
    p256_toy: Option<u32>,
    /// The P-256-shaped curve over this prime (`a = −3`, smallest prime-order `b`),
    /// e.g. the Goldilocks prime 18446744069414584321.
    #[arg(long)]
    a_minus_3_over: Option<u64>,
    /// Odd primes up to this bound enter the split/inert census.
    #[arg(long, default_value_t = 400)]
    ell_bound: u64,
    /// How many split primes (smallest first) to walk; both eigenlines each.
    #[arg(long, default_value_t = 3)]
    neighbours: usize,
    /// Also walk the ramified primes (ℓ | D, ℓ² ∤ D: one horizontal
    /// neighbour each, double eigenvalue t/2), the smallest `--neighbours` of them.
    #[arg(long, default_value_t = false)]
    include_ramified: bool,
    /// Largest ramified ℓ to walk (the kernel polynomial costs about ℓ⁴ log p field
    /// operations here, so ℓ in the hundreds takes minutes).
    #[arg(long, default_value_t = 100)]
    ramified_max_ell: u64,
    /// Steps along each eigenline (1 = the direct neighbours).
    #[arg(long, default_value_t = 1)]
    steps: u64,
    /// Seed for the planted logarithm, the targets and the controls.
    #[arg(long, default_value_t = 20261212)]
    seed: u64,
    /// Seeded point pairs per isogeny for the homomorphism/order check.
    #[arg(long, default_value_t = 8)]
    samples: u64,
    /// Search bound for the smallest `|a|` reachable by an F_p-isomorphism.
    #[arg(long, default_value_t = 4096)]
    model_bound: u64,
    /// Factor-base size (abscissae) for the exact yield identity and the bench manifest.
    #[arg(long, default_value_t = 64)]
    size: usize,
    /// Targets for the exact yield identity check (0 skips it).
    #[arg(long, default_value_t = 256)]
    targets: usize,
    /// Isomorphic re-scalings of the base curve to emit as controls.
    #[arg(long, default_value_t = 2)]
    controls: u64,
    /// Oracle for the bench manifest (`mitm`, `rep-join:m=3`, …).
    #[arg(long, default_value = "mitm")]
    oracle: String,
    /// Write the full JSON report here as well.
    #[arg(long)]
    pub out: Option<std::path::PathBuf>,
}

fn pt_json(p: ici::Pt) -> Value {
    if p.inf {
        json!(null)
    } else {
        json!([p.x.to_string(), p.y.to_string()])
    }
}

fn curve_json(e: &ici::Curve) -> Value {
    json!({"p": e.f.p.to_string(), "a": e.a.to_string(), "b": e.b.to_string(), "j": e.j_invariant().to_string()})
}

fn bench_command(e: &ici::Curve, n: u128, g: ici::Pt, size: usize, oracle: &str) -> Option<String> {
    if e.f.p >= (1u64 << 63) || n >= (1u128 << 63) {
        return None;
    }
    Some(format!(
        "ca-ic bench --prime-curve {},{},{},{},{},{} --factor-base prime-abscissa:size={size} --oracle {oracle}",
        e.f.p, e.a, e.b, n, g.x, g.y
    ))
}

pub fn run(args: &IsogenyClassArgs) -> Result<Value, String> {
    let started = std::time::Instant::now();
    // ── the base curve and its instance ──
    let (e0, n, g0, source) = if let Some(spec) = &args.curve {
        let parts: Vec<u64> = spec
            .split(',')
            .map(|t| t.trim().parse::<u64>().map_err(|e| format!("--curve: {e}")))
            .collect::<Result<_, _>>()?;
        if parts.len() != 4 && parts.len() != 6 {
            return Err("--curve takes P,A,B,N or P,A,B,N,GX,GY".into());
        }
        let e = ici::Curve::new(parts[0], parts[1], parts[2])?;
        let n = parts[3] as u128;
        let g = if parts.len() == 6 {
            ici::Pt::new(parts[4], parts[5])
        } else {
            e.first_point(1).ok_or("no affine point")?
        };
        if !e.is_on_curve(g) {
            return Err("--curve: generator is not on the curve".into());
        }
        if !e.mul(g, n).inf {
            return Err("--curve: [N]G ≠ O".into());
        }
        (e, n, g, json!({"kind": "explicit", "spec": spec}))
    } else if let Some(bits) = args.p256_toy {
        let (e, n) = ici::p256_shaped_toy(bits)?;
        let g = e.first_point(1).ok_or("no affine point")?;
        (
            e,
            n,
            g,
            json!({"kind": "p256-shaped-toy", "bits": bits, "rule": "largest p = 3 mod 4 below 2^bits; a = -3; smallest b with prime order and D not -3*sq or -4*sq"}),
        )
    } else if let Some(p) = args.a_minus_3_over {
        let (e, n) = ici::p256_shaped_over(p)?;
        let g = e.first_point(1).ok_or("no affine point")?;
        (
            e,
            n,
            g,
            json!({"kind": "a-minus-3-over", "p": p.to_string(), "rule": "a = -3; smallest b with prime order and D not -3*sq or -4*sq"}),
        )
    } else {
        return Err("give one of --curve, --p256-toy or --a-minus-3-over".into());
    };
    let census = ici::class_census(&e0, Some(n), args.ell_bound)?;
    if !census.order_is_prime {
        return Err(format!(
            "group order {n} is not prime: this instrument is for prime-order curves"
        ));
    }
    // planted logarithm k (evaluator custody: reported in the JSON so a
    // replay can verify; the bench manifest plants its own per the seed)
    let k = 1 + (ici::splitmix64(args.seed ^ 0x6B) as u128) % (n - 1);
    let q0 = e0.mul(g0, k);
    let model0 = ici::model_census(&e0, args.model_bound);

    // ── neighbours, with transport ──
    let mut neighbours = Vec::new();
    let mut yield_rows = Vec::new();
    let base0 = ici::abscissa_base(&e0, args.size);
    let targets: Vec<ici::Pt> = (0..args.targets as u64)
        .map(|i| {
            e0.mul(
                g0,
                1 + (ici::splitmix64(args.seed ^ (i << 8) ^ 0x7A) as u128) % (n - 1),
            )
        })
        .collect();
    let m3_ok = args.size <= 1024;
    let dec0_m2 = ici::decomposable(&e0, &base0, &targets, 2);
    let dec0_m3 = if m3_ok {
        ici::decomposable(&e0, &base0, &targets, 3)
    } else {
        Vec::new()
    };
    yield_rows.push(json!({
        "curve": "E0", "base": "prime-abscissa on E0", "size": args.size, "signed_points": base0.len(),
        "targets": targets.len(),
        "decomposable_m2": dec0_m2.iter().filter(|&&b| b).count(),
        "decomposable_m3": if m3_ok { json!(dec0_m3.iter().filter(|&&b| b).count()) } else { json!(null) },
    }));
    let ramified: Vec<&ici::PrimeCensus> = if args.include_ramified {
        census.ramified_primes().filter(|c| c.ell <= args.ramified_max_ell).take(args.neighbours).collect()
    } else {
        Vec::new()
    };
    for pc in census.horizontal_primes().take(args.neighbours).chain(ramified) {
        for (eigen_index, &lam) in pc.eigenvalues.iter().enumerate() {
            let mut cur = e0;
            let mut g = g0;
            let mut q = q0;
            let mut chain: Vec<(ici::Isogeny, ici::Pullback)> = Vec::new();
            let mut checks = 0u64;
            for _ in 0..args.steps {
                let iso = ici::Isogeny::horizontal(cur, pc.ell, lam)?;
                checks += iso.verify(n, args.seed ^ pc.ell, args.samples)?;
                let pb = iso.pullback(n)?;
                g = iso.apply(g)?;
                q = iso.apply(q)?;
                cur = iso.codomain;
                chain.push((iso, pb));
            }
            // logarithm preserved?
            let log_ok = cur.mul(g, k) == q;
            let model = ici::model_census(&cur, args.model_bound);
            let c2 = ici::class_census(&cur, Some(n), 3)?;
            // exact yield identity: F' on E', F = pullback(F') on E0; the transported
            // targets φ(R) decompose over F' exactly when R decomposes over F.
            let far_base = ici::abscissa_base(&cur, args.size);
            let mut pulled = Vec::with_capacity(far_base.len());
            for &fp in &far_base {
                let mut x = fp;
                for (_, pb) in chain.iter().rev() {
                    x = pb.apply(x)?;
                }
                pulled.push(x);
            }
            let mut far_targets = Vec::with_capacity(targets.len());
            for &r in &targets {
                let mut x = r;
                for (iso, _) in &chain {
                    x = iso.apply(x)?;
                }
                far_targets.push(x);
            }
            let far_m2 = ici::decomposable(&cur, &far_base, &far_targets, 2);
            let pulled_m2 = ici::decomposable(&e0, &pulled, &targets, 2);
            let mismatch_m2 = far_m2
                .iter()
                .zip(&pulled_m2)
                .filter(|(a, b)| a != b)
                .count();
            let (far_m3_count, pulled_m3_count, mismatch_m3) = if m3_ok {
                let far_m3 = ici::decomposable(&cur, &far_base, &far_targets, 3);
                let pulled_m3 = ici::decomposable(&e0, &pulled, &targets, 3);
                (
                    json!(far_m3.iter().filter(|&&b| b).count()),
                    json!(pulled_m3.iter().filter(|&&b| b).count()),
                    json!(far_m3
                        .iter()
                        .zip(&pulled_m3)
                        .filter(|(a, b)| a != b)
                        .count()),
                )
            } else {
                (json!(null), json!(null), json!(null))
            };
            // the far curve's own abscissa base, same targets transported: the per-curve yield
            yield_rows.push(json!({
                "curve": format!("E_l{}_e{}", pc.ell, eigen_index), "ell": pc.ell, "eigenvalue": lam,
                "base": "prime-abscissa on E' (= pullback on E0)", "size": args.size,
                "signed_points": far_base.len(), "targets": far_targets.len(),
                "decomposable_m2": far_m2.iter().filter(|&&b| b).count(),
                "decomposable_m3": far_m3_count,
                "pullback_decomposable_m2": pulled_m2.iter().filter(|&&b| b).count(),
                "pullback_decomposable_m3": pulled_m3_count,
                "identity_mismatches_m2": mismatch_m2,
                "identity_mismatches_m3": mismatch_m3,
            }));
            neighbours.push(json!({
                "ell": pc.ell, "eigenvalue": lam, "eigen_index": eigen_index, "steps": args.steps,
                "kronecker": pc.kronecker, "ramified": pc.kronecker == 0,
                "codomain": curve_json(&cur),
                "same_discriminant": c2.disc == census.disc,
                "verification": {"checks": checks, "logarithm_preserved": log_ok,
                                 "pullback_points_checked": pulled.len()},
                "generator": pt_json(g), "target": pt_json(q),
                "model": model,
                "kernel_polynomials": chain.iter().map(|(iso, _)| iso.kernel.iter().map(|c| c.to_string()).collect::<Vec<_>>()).collect::<Vec<_>>(),
                "bench": bench_command(&cur, n, g, args.size, &args.oracle),
            }));
        }
    }
    // ── isomorphic controls ──
    let mut controls = Vec::new();
    for i in 0..args.controls {
        let u = 2 + ici::splitmix64(args.seed ^ 0xC0 ^ i) % (e0.f.p - 3);
        let (eu, map) = ici::rescale(&e0, u)?;
        let gu = map(g0);
        let qu = map(q0);
        let ok = eu.mul(gu, k) == qu && eu.is_on_curve(gu);
        let base_u = ici::abscissa_base(&eu, args.size);
        let t_u: Vec<ici::Pt> = targets.iter().map(|&r| map(r)).collect();
        let m2 = ici::decomposable(&eu, &base_u, &t_u, 2);
        let m3 = if m3_ok {
            json!(ici::decomposable(&eu, &base_u, &t_u, 3)
                .iter()
                .filter(|&&b| b)
                .count())
        } else {
            json!(null)
        };
        yield_rows.push(json!({
            "curve": format!("E0_u{i}"), "base": "prime-abscissa on an isomorphic model", "size": args.size,
            "signed_points": base_u.len(), "targets": t_u.len(),
            "decomposable_m2": m2.iter().filter(|&&b| b).count(), "decomposable_m3": m3,
        }));
        controls.push(json!({
            "u": u.to_string(), "curve": curve_json(&eu), "logarithm_preserved": ok,
            "model": ici::model_census(&eu, args.model_bound),
            "bench": bench_command(&eu, n, gu, args.size, &args.oracle),
        }));
    }
    Ok(json!({
        "schema_version": 1, "operation": "isogeny-class", "status": "complete",
        "source": source,
        "instance": {"curve": curve_json(&e0), "order": n.to_string(), "order_is_prime": census.order_is_prime,
                     "generator": pt_json(g0), "target": pt_json(q0), "planted_log": k.to_string(),
                     "seed": args.seed, "model": model0,
                     "bench": bench_command(&e0, n, g0, args.size, &args.oracle)},
        "class": {"trace": census.trace.to_string(), "disc": census.disc.to_string(),
                  "conductor": census.conductor, "fundamental_disc": census.fundamental_disc.map(|d| d.to_string()),
                  "conductor_search_bound": census.conductor_search_bound,
                  "two_is_inert": census.disc.rem_euclid(8) == 5,
                  "ell_bound": args.ell_bound,
                  "split": census.horizontal_primes().map(|c| json!({"ell": c.ell, "eigenvalues": c.eigenvalues})).collect::<Vec<_>>(),
                  "inert": census.primes.iter().filter(|c| c.kronecker == -1).map(|c| c.ell).collect::<Vec<_>>(),
                  "ramified_or_vertical": census.primes.iter().filter(|c| c.kronecker == 0).map(|c| json!({"ell": c.ell, "ell_squared_divides_disc": c.ell_squared_divides_disc,
                        "volcano": c.volcano.as_ref().map(|v| serde_json::to_value(v).unwrap_or(Value::Null))})).collect::<Vec<_>>()},
        "neighbours": neighbours,
        "controls": controls,
        "exact_yield": {"note": "decomposable targets by exhaustive lookup; identity_mismatches must be 0 (transport-invariance lemma)",
                        "rows": yield_rows},
        "wall_seconds": started.elapsed().as_secs_f64(),
    }))
}

fn s(v: &Value) -> String {
    match v {
        Value::String(t) => t.clone(),
        Value::Null => "—".into(),
        other => other.to_string(),
    }
}

pub fn display(report: &Value) {
    let i = &report["instance"];
    let c = &report["class"];
    println!(
        "E0: y^2 = x^3 + {} x + {} over F_{}   #E = {} (prime: {})   j = {}",
        s(&i["curve"]["a"]),
        s(&i["curve"]["b"]),
        s(&i["curve"]["p"]),
        s(&i["order"]),
        s(&i["order_is_prime"]),
        s(&i["curve"]["j"])
    );
    println!(
        "trace {}   D = {}   conductor {}   2 inert: {}   split primes <= {}: {}",
        s(&c["trace"]),
        s(&c["disc"]),
        s(&c["conductor"]),
        s(&c["two_is_inert"]),
        s(&c["ell_bound"]),
        c["split"]
            .as_array()
            .map(|v| v
                .iter()
                .map(|s| s["ell"].to_string())
                .collect::<Vec<_>>()
                .join(" "))
            .unwrap_or_default()
    );
    for r in c["ramified_or_vertical"].as_array().into_iter().flatten() {
        if let Some(v) = r.get("volcano").filter(|v| !v.is_null()) {
            println!(
                "ell = {} divides D to the power {}: {}-volcano height {}, crater edges {}, rational subgroups {}, level {} (horizontal from E0: {})",
                s(&r["ell"]),
                s(&v["v_ell_disc"]),
                s(&r["ell"]),
                s(&v["height"]),
                1 + v["kronecker_core"].as_i64().unwrap_or(0),
                s(&v["rational_subgroups"]),
                s(&v["level"]),
                s(&v["horizontal_here"])
            );
        }
    }
    println!(
        "model(E0): a=-3 reachable {}   smallest |a| {}   2-torsion {}",
        s(&i["model"]["a_minus_3_model"]),
        s(&i["model"]["smallest_abs_a"]),
        s(&i["model"]["has_rational_2_torsion"])
    );
    println!(
        "{:<6} {:>4} {:>3} {:>22} {:>8} {:>10} {:>8} {:>6}",
        "", "ell", "lam", "j'", "a=-3", "min|a|", "checks", "log"
    );
    for nb in report["neighbours"].as_array().into_iter().flatten() {
        println!(
            "{:<6} {:>4} {:>3} {:>22} {:>8} {:>10} {:>8} {:>6}",
            "E'",
            s(&nb["ell"]),
            s(&nb["eigenvalue"]),
            s(&nb["codomain"]["j"]),
            s(&nb["model"]["a_minus_3_model"]),
            s(&nb["model"]["smallest_abs_a"]),
            s(&nb["verification"]["checks"]),
            s(&nb["verification"]["logarithm_preserved"])
        );
    }
    println!(
        "exact yield (size {}):",
        s(&report["exact_yield"]["rows"][0]["size"])
    );
    for r in report["exact_yield"]["rows"]
        .as_array()
        .into_iter()
        .flatten()
    {
        println!(
            "  {:<12} m2 {:>5}/{:<5} m3 {:>5}   pullback m2 {:>5} m3 {:>5}   mismatches m2 {} m3 {}",
            r["curve"].as_str().unwrap_or("?"), s(&r["decomposable_m2"]), s(&r["targets"]), s(&r["decomposable_m3"]),
            s(&r["pullback_decomposable_m2"]), s(&r["pullback_decomposable_m3"]),
            s(&r["identity_mismatches_m2"]), s(&r["identity_mismatches_m3"])
        );
    }
}
