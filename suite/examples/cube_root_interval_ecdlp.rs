//! Cube-root / preprocessing tradeoff for prime-field interval ECDLP —
//! the measured crossover.
//!
//! Task: "establish a drastic breakthrough or cube-root algorithm for
//! prime-field ECDLP" — the cube-root half. The tradeoff (Hellman
//! `S·T² = N`; Mihalcik 2010; Bernstein–Lange, *Computing small discrete
//! logarithms faster*, LATINCRYPT 2012; online-optimality by
//! Corrigan-Gibbs–Kogan, EUROCRYPT 2018) applied to interval ECDLP: a
//! width-`w` interval DLP goes from `√w` (plain) to `w^(1/3)` online at
//! a one-time `w^(2/3)` precompute, amortised over `L` targets.
//!
//! This example measures the crossover on a toy prime-field curve
//! (`demo_group_mid`, order 98893): for each interval width it reports
//! (a) the plain interval-BSGS cost (the matched `√w` reference — same
//! group, targets and host), (b) the precompute ops + table size,
//! (c) the per-target online ops, (d) the target-count crossover `L*`
//! where the tradeoff wins, with the totals at `L*` and `L*−1` computed
//! from the measured per-target counts (group-op counts are
//! deterministic — identical every run; wall time is reported as
//! exploratory only, shared host).
//!
//! The 256-bit verdict is arithmetic on the measured formulas, not a
//! measurement: at `w = 2^256` the precompute `≈ 2^170.7` exceeds the
//! `2^128` security level and the amortisation crossover
//! `L* ≈ w^(1/6)/2 ≈ 2^41.7` targets — the corpus verdict "none of this
//! dents 256-bit curves in practice" (crypto
//! `RESEARCH_ECDLP_STATE_OF_THE_ART.md` §1a), confirmed.
//!
//! Storage caveat (honest scope): this construction *stores* the full
//! `w^(2/3)`-entry table; Bernstein–Lange's non-uniform advice compresses
//! it to `≈ w^(1/3)` bits. The *work* tradeoff is identical; this
//! measures the work, not the advice size.
//!
//! Run:
//!   cargo run --release --example cube_root_interval_ecdlp

use std::collections::HashMap;
use std::time::Instant;

use cryptanalysis_suite::cryptanalysis::ecdlp_variants::{
    bsgs_textbook,
    cube_root::{interval_precompute, interval_solve_with_table},
    demo_group_mid, EcGroup,
};
use cryptanalysis_suite::ecc::point::Point;
use num_bigint::BigUint;

const N_TARGETS: usize = 32;
const WIDTHS: &[u64] = &[256, 1024, 4096, 16_384, 65_536];
const LO: u64 = 1000;

/// Full-coordinate key (no negation fold — a folded x-key can shadow
/// the correct log when P and −P both appear; the example cannot use
/// the crate-internal `key`).
fn point_key(p: &Point) -> (Vec<u8>, Vec<u8>) {
    match p {
        Point::Infinity => (Vec::new(), Vec::new()),
        Point::Affine { x, y } => (
            x.value.to_bytes_be().to_vec(),
            y.value.to_bytes_be().to_vec(),
        ),
    }
}

/// The plain interval-BSGS reference (`√w`): solves `Q = x·G` for
/// `x ∈ [lo, lo+w)` without preprocessing. Returns the counted ops.
fn interval_bsgs(group: &EcGroup, q: &Point, lo: &BigUint, w: u64) -> Result<u64, &'static str> {
    group.reset();
    let m = ((w as f64).sqrt().ceil()) as u64;
    let mut baby: HashMap<(Vec<u8>, Vec<u8>), u64> = HashMap::with_capacity(m as usize + 1);
    let mut bp = group.identity();
    for j in 0..=m {
        baby.entry(point_key(&bp)).or_insert(j);
        bp = group.add(&bp, group.generator());
    }
    // Giant steps: Q' = Q − lo·G = y·G with y ∈ [0, w); walk Q' − i·m·G.
    let base = group.mul_setup(lo);
    let mut gp = group.add(q, &group.neg(&base));
    let step = group.mul_setup(&BigUint::from(m));
    let neg_step = group.neg(&step);
    for i in 0..=w / m + 1 {
        if let Some(&j) = baby.get(&point_key(&gp)) {
            let y = BigUint::from(i) * BigUint::from(m) + BigUint::from(j);
            // The hit solves the reduced target Q' = Q − lo·G = y·G;
            // verify the full log lo + y against Q.
            let x_full = &y + lo;
            let check = group.generator().scalar_mul(&x_full, group.a());
            if &check == q {
                return Ok(group.group_ops());
            }
        }
        gp = group.add(&gp, &neg_step);
    }
    Err("target outside interval (internal)")
}

struct Row {
    width: u64,
    plain_avg: f64,
    full_bsgs_avg: f64,
    pre_ops: u64,
    table_size: usize,
    online_avg: f64,
    crossover_l: u64,
    tradeoff_at_c: u64,
    plain_at_c: u64,
    ok: bool,
}

fn main() {
    let group = demo_group_mid();
    let n = group.order().clone();
    println!("Cube-root / preprocessing tradeoff — interval ECDLP crossover");
    println!(
        "group: {} (order {}), interval lo = {LO}, {N_TARGETS} planted targets per width",
        group_order_name(),
        n
    );
    println!("op counts are deterministic; wall time is exploratory (shared host)\n");

    let mut rows = Vec::new();
    for &w in WIDTHS {
        assert!(LO + w < n_u64(&n), "width {w} must fit the group");
        // Planted targets, well-spread inside the interval (7919 coprime to w−1).
        let xs: Vec<u64> = (0..N_TARGETS)
            .map(|i| LO + 1 + (i as u64 * 7919) % (w - 1))
            .collect();
        let qs: Vec<Point> = xs
            .iter()
            .map(|&x| group.mul_setup(&BigUint::from(x)))
            .collect();

        // (a) plain interval BSGS reference.
        let mut plain_total = 0u64;
        for q in &qs {
            plain_total += interval_bsgs(&group, q, &BigUint::from(LO), w).expect("plain solve");
        }
        let plain_avg = plain_total as f64 / N_TARGETS as f64;

        // secondary reference: full-group textbook BSGS (ignores the interval).
        let mut full_total = 0u64;
        for q in &qs {
            let sol = bsgs_textbook(&group, q).expect("full bsgs");
            full_total += sol.group_ops;
        }
        let full_avg = full_total as f64 / N_TARGETS as f64;

        // (b) precompute (once per width).
        group.reset();
        let t0 = Instant::now();
        let table = interval_precompute(&group, &BigUint::from(LO), &BigUint::from(LO + w))
            .expect("precompute");
        let pre_ops = group.group_ops();
        let pre_wall = t0.elapsed();

        // (c) online per target.
        let mut online_total = 0u64;
        let mut ok = true;
        let t1 = Instant::now();
        for (x, q) in xs.iter().zip(qs.iter()) {
            group.reset();
            let got = interval_solve_with_table(&group, q, &table).expect("online solve");
            online_total += group.group_ops();
            ok &= &got == &BigUint::from(*x);
        }
        let online_wall = t1.elapsed();
        let online_avg = online_total as f64 / N_TARGETS as f64;

        // (d) crossover L*: pre + L·online < L·plain  ⇔  L > pre/(plain − online).
        let crossover_l = if plain_avg > online_avg {
            ((pre_ops as f64) / (plain_avg - online_avg)).ceil() as u64
        } else {
            u64::MAX
        };
        let tradeoff_at_c = pre_ops + (crossover_l as f64 * online_avg) as u64;
        let plain_at_c = (crossover_l as f64 * plain_avg) as u64;

        let row = Row {
            width: w,
            plain_avg,
            full_bsgs_avg: full_avg,
            pre_ops,
            table_size: table.size(),
            online_avg,
            crossover_l,
            tradeoff_at_c,
            plain_at_c,
            ok,
        };
        println!(
            "width {:>6}: plain √w avg {:>8.1} | full-BSGS avg {:>8.1} | precompute {:>7} ops (table {}, {:.1} ms) | online avg {:>6.1} ops ({:.1} ms for {}) | crossover L* = {} | at L*: tradeoff {} vs plain {} | all recovered: {}",
            row.width,
            row.plain_avg,
            row.full_bsgs_avg,
            row.pre_ops,
            row.table_size,
            pre_wall.as_secs_f64() * 1e3,
            row.online_avg,
            online_wall.as_secs_f64() * 1e3,
            N_TARGETS,
            row.crossover_l,
            row.tradeoff_at_c,
            row.plain_at_c,
            row.ok,
        );
        rows.push(row);
    }

    println!("\nDerived 256-bit verdict (arithmetic on the measured formulas, NOT a measurement):");
    println!("  w = 2^256: precompute ≈ 2^170.7 > the 2^128 security level; online ≈ 2^85.3; plain ≈ 2^128.");
    println!(
        "  amortisation crossover L* ≈ w^(1/6)/2 ≈ 2^41.7 targets — absurd: the corpus verdict"
    );
    println!("  \"none of this dents 256-bit curves in practice\" (crypto RESEARCH_ECDLP_STATE_OF_THE_ART.md §1a) holds.");
    println!(
        "\nStorage caveat: this construction stores the full w^(2/3) table; Bernstein–Lange's"
    );
    println!(
        "non-uniform advice compresses it to ≈ w^(1/3) bits — the work tradeoff is identical,"
    );
    println!("the storage is not. This measures the work, not the advice size.");
    println!("\nReproduce: cargo run --release --example cube_root_interval_ecdlp");
    println!("(op counts deterministic; wall times host-dependent)");

    // Fail loudly if any target was not recovered.
    assert!(rows.iter().all(|r| r.ok), "a width failed correctness");
}

fn group_order_name() -> &'static str {
    "demo_group_mid (F_99013, y² = x³ + 6x + 4)"
}

fn n_u64(n: &BigUint) -> u64 {
    use num_traits::ToPrimitive;
    n.to_u64().unwrap_or(u64::MAX)
}
