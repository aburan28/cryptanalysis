//! ZS-2 runner: how many of the `(1 + 2J)^d` scale groups of Zhang's (9.3) does
//! the error budget actually need?
//!
//! Grid, seeds and criteria are frozen in
//! `ecdlp-ideas/zhang-l-half-sphere-sums-20261216/zs2-scale-groups/PROTOCOL.md`
//! and `seeds.json`. `--jsonl` writes the machine-readable record.
//!
//! ```text
//! cargo run --release --example zhang_scale_groups_run
//! cargo run --release --example zhang_scale_groups_run -- --jsonl > results.jsonl
//! ```

use cryptanalysis_suite::cryptanalysis::zhang_scale_groups::{
    analyse, group_sums, group_sums_forms, least_squares, p1_tolerance, smoothed_sum,
    smoothing_error_bound, Concentration, Decomposition, FormInstance, Instance, TermTable,
};

const SEED_QUAD: u64 = 7_719_216_443_002_511_171;
const SEED_LIN: u64 = 2_863_311_530_482_048_843;
const SEED_IV: u64 = 1_181_783_497_276_652_981;
const SEED_FORM: u64 = 4_611_686_018_427_387_847;
/// Protocol amendment A2: the preprint's bound at A_0 = 4 is below the f64
/// floor; A_0 = 3 puts it above, and gives the same J on this grid.
const A0: f64 = 3.0;
const LENGTHS: [f64; 5] = [1.0, 2.0, 4.0, 8.0, 16.0];
const INSTANCES: u64 = 3;
const EPS: [i32; 2] = [-10, -20];

struct Cell {
    d: usize,
    len: f64,
    instance: u64,
    control: bool,
    eps_exp: i32,
    j: usize,
    conc: Concentration,
    /// `sum_z |W(z)|`, for the protocol's `2^-30` precision floor.
    mass: f64,
}

impl Cell {
    /// Protocol §4: a cell whose smoothed sum is below `2^-30` times the mass
    /// is reported and excluded from the fits.
    fn above_floor(&self) -> bool {
        self.conc.total_abs >= self.mass * 2f64.powi(-30)
    }
}

fn box_for(d: usize) -> (i64, f64) {
    // The box must cover 4R in every coordinate; memory is (1+2J) m^{d-1}.
    match d {
        1 => (96, 24.0),
        2 => (96, 24.0),
        3 => (96, 24.0),
        _ => (40, 10.0),
    }
}

fn main() {
    let jsonl = std::env::args().any(|a| a == "--jsonl");
    let mut cells: Vec<Cell> = Vec::new();
    let mut p1: Vec<(usize, f64, u64, f64, f64, f64, f64)> = Vec::new();
    let mut shell_demo: Vec<(usize, usize, f64, f64)> = Vec::new();

    for &d in &[1usize, 2, 3] {
        let (n, r) = box_for(d);
        for &len in &LENGTHS {
            for instance in 0..INSTANCES {
                let inst = Instance::sampled(d, n, r, len, (SEED_QUAD, SEED_LIN, SEED_IV), instance);
                // P1: the smoothed sum against the sharp one, against the bound.
                let smooth = smoothed_sum(&inst, A0);
                let sharp = inst.sharp_sum();
                let mass = inst.absolute_mass();
                let bound = smoothing_error_bound(d, A0, mass);
                let noise = inst.summation_noise();
                let tol = p1_tolerance(d, A0, mass, noise);
                p1.push((d, len, instance, smooth.minus(sharp).abs(), bound, tol, noise));

                for control in [false, true] {
                    let how =
                        if control { Decomposition::EqualMass } else { Decomposition::Telescope };
                    let tables: Vec<TermTable> = inst
                        .intervals
                        .iter()
                        .map(|iv| TermTable::build(iv, A0, inst.n, how))
                        .collect();
                    let gs = group_sums(&inst, &tables);
                    let j = gs.j;
                    for &e in &EPS {
                        let conc = analyse(&gs, 2f64.powi(e));
                        cells.push(Cell { d, len, instance, control, eps_exp: e, j, conc, mass });
                    }
                    // P3 profile for one representative cell.
                    if d == 3 && (len - 16.0).abs() < 0.5 && instance == 0 {
                        let mut maxs = vec![0.0f64; d * j + 1];
                        let mut cnt = vec![0usize; d * j + 1];
                        for (g, &c) in gs.values.iter().enumerate() {
                            let s = gs.shell_of(g);
                            maxs[s] = maxs[s].max(c.abs());
                            cnt[s] += 1;
                        }
                        for s in 0..=d * j {
                            shell_demo.push((
                                usize::from(control),
                                s,
                                maxs[s],
                                cnt[s] as f64,
                            ));
                        }
                    }
                }
            }
        }
    }

    // ZS-2b (amendment A3): d interval restrictions on linear forms over s = 2
    // variables, the correlated regime of Theorem 9.1.
    let mut cells_b: Vec<Cell> = Vec::new();
    let mut p1_b: Vec<(usize, f64, u64, f64, f64, f64, f64)> = Vec::new();
    for &d in &[3usize, 4, 5] {
        let lens: &[f64] = if d == 5 { &LENGTHS[..2] } else { &LENGTHS };
        for &len in lens {
            for instance in 0..INSTANCES {
                let inst = FormInstance::sampled(
                    d,
                    2,
                    96,
                    24.0,
                    len,
                    (SEED_QUAD, SEED_LIN, SEED_IV, SEED_FORM),
                    instance,
                );
                let smooth = inst.smoothed_sum(A0);
                let sharp = inst.sharp_sum_ordered(false);
                let mass = inst.absolute_mass();
                let bound = smoothing_error_bound(d, A0, mass);
                let noise = inst.summation_noise();
                let tol = p1_tolerance(d, A0, mass, noise);
                p1_b.push((d, len, instance, smooth.minus(sharp).abs(), bound, tol, noise));
                for control in [false, true] {
                    let how =
                        if control { Decomposition::EqualMass } else { Decomposition::Telescope };
                    let tables: Vec<TermTable> = inst
                        .intervals
                        .iter()
                        .enumerate()
                        .map(|(i, iv)| TermTable::build(iv, A0, inst.form_range(i), how))
                        .collect();
                    let gs = group_sums_forms(&inst, &tables);
                    let j = gs.j;
                    for &e in &EPS {
                        let conc = analyse(&gs, 2f64.powi(e));
                        cells_b.push(Cell {
                            d,
                            len,
                            instance,
                            control,
                            eps_exp: e,
                            j,
                            conc,
                            mass,
                        });
                    }
                }
            }
        }
    }

    if jsonl {
        for (d, len, instance, err, bound, tol, noise) in &p1_b {
            println!(
                "{{\"record\":\"p1b\",\"d\":{d},\"s\":2,\"L\":{len},\"instance\":{instance},\
\"smooth_minus_sharp\":{err:.6e},\"paper_bound\":{bound:.6e},\"tolerance\":{tol:.6e},\
\"summation_noise\":{noise:.6e},\"pass\":{}}}",
                err <= tol
            );
        }
        for c in &cells_b {
            println!(
                "{{\"record\":\"cellb\",\"d\":{},\"s\":2,\"L\":{},\"instance\":{},\"control\":{},\
\"eps\":\"2^{}\",\"J\":{},\"groups\":{},\"needed_oracle\":{},\"simplex_a\":{},\
\"simplex_groups\":{},\"kappa\":{:.6},\"kappa_r2\":{:.6},\"total_abs\":{:.6e},\
\"mass\":{:.6e},\"above_floor\":{}}}",
                c.d, c.len, c.instance, c.control, c.eps_exp, c.j,
                c.conc.total_groups, c.conc.needed_oracle, c.conc.simplex_a,
                c.conc.simplex_groups, c.conc.kappa, c.conc.kappa_r2, c.conc.total_abs,
                c.mass, c.above_floor()
            );
        }
        for (d, len, instance, err, bound, tol, noise) in &p1 {
            println!(
                "{{\"record\":\"p1\",\"d\":{d},\"L\":{len},\"instance\":{instance},\
\"smooth_minus_sharp\":{err:.6e},\"paper_bound\":{bound:.6e},\"tolerance\":{tol:.6e},\
\"summation_noise\":{noise:.6e},\"pass\":{}}}",
                err <= tol
            );
        }
        for c in &cells {
            println!(
                "{{\"record\":\"cell\",\"d\":{},\"L\":{},\"instance\":{},\"control\":{},\
\"eps\":\"2^{}\",\"J\":{},\"groups\":{},\"needed_oracle\":{},\"simplex_a\":{},\
\"simplex_groups\":{},\"kappa\":{:.6},\"kappa_r2\":{:.6},\"total_abs\":{:.6e},\
\"mass\":{:.6e},\"above_floor\":{}}}",
                c.d,
                c.len,
                c.instance,
                c.control,
                c.eps_exp,
                c.j,
                c.conc.total_groups,
                c.conc.needed_oracle,
                c.conc.simplex_a,
                c.conc.simplex_groups,
                c.conc.kappa,
                c.conc.kappa_r2,
                c.conc.total_abs,
                c.mass,
                c.above_floor()
            );
        }
        for (control, shell, max_abs, count) in &shell_demo {
            println!(
                "{{\"record\":\"shell\",\"control\":{},\"shell\":{shell},\
\"max_abs\":{max_abs:.6e},\"count\":{count}}}",
                *control == 1
            );
        }
        return;
    }

    println!("# ZS-2: scale-group concentration in Zhang's (9.3)");
    println!("# protocol ecdlp-ideas/zhang-l-half-sphere-sums-20261216/zs2-scale-groups/PROTOCOL.md");

    println!("\n# P1 - the smoothed sum against the sharp one");
    println!("# tolerance = max(the preprint's own bound at A_0 = 3, 8x the measured round-off)");
    println!(
        "{:>3} {:>5} {:>4} {:>14} {:>13} {:>13} {:>13} {:>5}",
        "d", "L", "inst", "|smooth-sharp|", "paper bound", "round-off", "tolerance", "pass"
    );
    for (d, len, instance, err, bound, tol, noise) in &p1 {
        println!(
            "{d:>3} {len:>5.0} {instance:>4} {err:>14.3e} {bound:>13.3e} {noise:>13.3e} \
{tol:>13.3e} {:>5}",
            if err <= tol { "yes" } else { "NO" }
        );
    }

    for &control in &[false, true] {
        let label = if control { "equal-mass control" } else { "telescope (9.2)" };
        println!("\n# Cells - {label}");
        println!(
            "{:>3} {:>5} {:>4} {:>3} {:>8} {:>7} {:>9} {:>6} {:>8} {:>7} {:>6}",
            "d", "L", "inst", "J", "groups", "eps", "needed", "frac", "simplexA", "simplexN", "kappa"
        );
        for c in cells.iter().filter(|c| c.control == control) {
            println!(
                "{:>3} {:>5.0} {:>4} {:>3} {:>8} {:>7} {:>9} {:>6.3} {:>8} {:>7} {:>6.2}",
                c.d,
                c.len,
                c.instance,
                c.j,
                c.conc.total_groups,
                format!("2^{}", c.eps_exp),
                c.conc.needed_oracle,
                c.conc.needed_oracle as f64 / c.conc.total_groups as f64,
                c.conc.simplex_a,
                c.conc.simplex_groups,
                c.conc.kappa
            );
        }
    }

    println!("\n# P2 - gamma in k(J) ~ J^gamma, fitted over the L sweep (3 instances pooled)");
    println!(
        "{:>3} {:>7} {:>20} {:>8} {:>6} {:>10}",
        "d", "eps", "decomposition", "gamma", "R^2", "H0: d"
    );
    for &d in &[1usize, 2, 3] {
        for &e in &EPS {
            for &control in &[false, true] {
                let pts: Vec<(f64, f64)> = cells
                    .iter()
                    .filter(|c| c.d == d && c.eps_exp == e && c.control == control)
                    .filter(|c| c.above_floor())
                    .map(|c| ((c.j as f64).log2(), (c.conc.needed_oracle as f64).log2()))
                    .collect();
                if pts.len() < 3 {
                    continue;
                }
                let (gamma, r2) = least_squares(&pts);
                println!(
                    "{d:>3} {:>7} {:>20} {gamma:>8.3} {r2:>6.3} {:>10}",
                    format!("2^{e}"),
                    if control { "equal-mass control" } else { "telescope (9.2)" },
                    d
                );
            }
        }
    }

    println!("\n# P4 - does the simplex radius grow with J? (slope of A against J)");
    println!("{:>3} {:>7} {:>20} {:>8} {:>6}", "d", "eps", "decomposition", "slope", "R^2");
    for &d in &[1usize, 2, 3] {
        for &e in &EPS {
            for &control in &[false, true] {
                let pts: Vec<(f64, f64)> = cells
                    .iter()
                    .filter(|c| c.d == d && c.eps_exp == e && c.control == control)
                    .filter(|c| c.above_floor())
                    .map(|c| (c.j as f64, c.conc.simplex_a as f64))
                    .collect();
                if pts.len() < 3 {
                    continue;
                }
                let (slope, r2) = least_squares(&pts);
                println!(
                    "{d:>3} {:>7} {:>20} {slope:>8.3} {r2:>6.3}",
                    format!("2^{e}"),
                    if control { "equal-mass control" } else { "telescope (9.2)" }
                );
            }
        }
    }

    println!("\n# ZS-2b (A3) - P1 on correlated forms, s = 2");
    println!(
        "{:>3} {:>5} {:>4} {:>14} {:>13} {:>13} {:>5}",
        "d", "L", "inst", "|smooth-sharp|", "paper bound", "tolerance", "pass"
    );
    for (d, len, instance, err, bound, tol, _) in &p1_b {
        println!(
            "{d:>3} {len:>5.0} {instance:>4} {err:>14.3e} {bound:>13.3e} {tol:>13.3e} {:>5}",
            if err <= tol { "yes" } else { "NO" }
        );
    }

    for &control in &[false, true] {
        let label = if control { "equal-mass control" } else { "telescope (9.2)" };
        println!("\n# ZS-2b cells, s = 2 - {label}");
        println!(
            "{:>3} {:>5} {:>4} {:>3} {:>8} {:>7} {:>9} {:>6} {:>8} {:>7} {:>6}",
            "d", "L", "inst", "J", "groups", "eps", "needed", "frac", "simplexA", "simplexN",
            "kappa"
        );
        for c in cells_b.iter().filter(|c| c.control == control) {
            println!(
                "{:>3} {:>5.0} {:>4} {:>3} {:>8} {:>7} {:>9} {:>6.3} {:>8} {:>7} {:>6.2} {:>7}",
                c.d, c.len, c.instance, c.j, c.conc.total_groups,
                format!("2^{}", c.eps_exp), c.conc.needed_oracle,
                c.conc.needed_oracle as f64 / c.conc.total_groups as f64,
                c.conc.simplex_a, c.conc.simplex_groups, c.conc.kappa,
                if c.above_floor() { "" } else { "<floor" }
            );
        }
    }

    println!("\n# ZS-2b - gamma in k(J) ~ J^gamma, correlated forms (s = 2)");
    println!(
        "{:>3} {:>7} {:>20} {:>8} {:>6} {:>10}",
        "d", "eps", "decomposition", "gamma", "R^2", "H0: d"
    );
    for &d in &[3usize, 4, 5] {
        for &e in &EPS {
            for &control in &[false, true] {
                let all = cells_b
                    .iter()
                    .filter(|c| c.d == d && c.eps_exp == e && c.control == control)
                    .count();
                let pts: Vec<(f64, f64)> = cells_b
                    .iter()
                    .filter(|c| c.d == d && c.eps_exp == e && c.control == control)
                    .filter(|c| c.above_floor())
                    .map(|c| ((c.j as f64).log2(), (c.conc.needed_oracle as f64).log2()))
                    .collect();
                if pts.len() < 3 {
                    println!(
                        "{d:>3} {:>7} {:>20} {:>8} {:>6} {:>10}   ({} of {} cells above the floor)",
                        format!("2^{e}"),
                        if control { "equal-mass control" } else { "telescope (9.2)" },
                        "-",
                        "-",
                        d,
                        pts.len(),
                        all
                    );
                    continue;
                }
                let (gamma, r2) = least_squares(&pts);
                println!(
                    "{d:>3} {:>7} {:>20} {gamma:>8.3} {r2:>6.3} {:>10}   ({} of {} cells above the floor)",
                    format!("2^{e}"),
                    if control { "equal-mass control" } else { "telescope (9.2)" },
                    d,
                    pts.len(),
                    all
                );
            }
        }
    }

    println!("\n# P3 - shell profile, d = 3, L = 16 (max |C_g| by scale-index sum)");
    println!("{:>8} {:>6} {:>8} {:>14}", "which", "shell", "groups", "max |C_g|");
    for (control, shell, max_abs, count) in &shell_demo {
        println!(
            "{:>8} {shell:>6} {:>8.0} {max_abs:>14.3e}",
            if *control == 1 { "control" } else { "9.2" },
            count
        );
    }
}
