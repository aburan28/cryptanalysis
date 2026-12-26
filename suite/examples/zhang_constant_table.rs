//! Tables for `ecdlp-ideas/zhang-l-half-sphere-sums-20261216/constant-map/`:
//! where the `sqrt12` of Zhang's L[1/2] sphere-sum ECDLP algorithm comes from
//! and what each structural change to its schedule would buy.
//!
//! Run: `cargo run --release --example zhang_constant_table`
//!
//! Documentation arithmetic over a published preprint's own cost model. No
//! curve, no group, no measurement. `[pcc:unverified]`

use cryptanalysis_suite::cryptanalysis::zhang_constant::{
    all_options, crossover_bits, integer_params, levers, log2_rho_ops, log2_time_asymptotic,
    log2_time_integer, n_of_bits, options_below, required_constant, tuned_params, x_n, Form,
    Options, Schedule,
};

fn main() {
    let paper = Schedule::PAPER;
    if std::env::args().any(|a| a == "--tsv") {
        emit_tsv();
        return;
    }

    // ZS-2 reads back into the constant. The local factor of (10.2) is the
    // scale-group product of (9.3): `N_G = prod_i (1 + 2 J_i) ~ X_n^d = n^{d/2}`.
    // If an error budget needs only `needed ~ J^gamma` of those groups, the
    // factor is `n^{gamma/2}` and the schedule's `nu` is `2 d / gamma`.
    // Usage: `--gamma <label>:<d>:<gamma> ...`
    let args: Vec<String> = std::env::args().skip(1).collect();
    if args.first().is_some_and(|a| a == "--gamma") {
        println!("# ZS-2 read-back - a measured gamma as a schedule nu = 2d/gamma");
        println!(
            "{:>22} {:>4} {:>8} {:>8} {:>8} {:>9} {:>11}",
            "family", "d", "gamma", "nu", "c", "alpha*", "crossover"
        );
        for spec in args.iter().skip(1) {
            let mut it = spec.split(':');
            let family = it.next().unwrap_or("");
            let d: f64 = it.next().and_then(|v| v.parse().ok()).unwrap_or(f64::NAN);
            let gamma: f64 = it.next().and_then(|v| v.parse().ok()).unwrap_or(f64::NAN);
            let sched = Schedule { nu: 2.0 * d / gamma, ..Schedule::PAPER };
            let cross = crossover_bits(&sched, Form::Asymptotic, 16..8192);
            println!(
                "{family:>22} {d:>4.0} {gamma:>8.3} {:>8.3} {:>8.4} {:>9.4} {:>11}",
                sched.nu,
                sched.constant(),
                sched.optimal_alpha(),
                cross.map_or_else(|| "none".to_owned(), |b| b.to_string()),
            );
        }
        return;
    }

    println!("# Table 1 - the paper's own schedule at the integer rule (4.1), D* = 1");
    println!(
        "{:>5} {:>5} {:>4} {:>4} {:>3} {:>7} {:>7} {:>10} {:>10} {:>9}",
        "bits", "n", "a", "d", "g", "log2 B", "log2 Y", "log2 T", "c*X_n", "log2 rho"
    );
    for bits in [16_u32, 24, 32, 48, 64, 96, 128, 160, 192, 256, 384, 448, 512, 768, 1024] {
        let n = n_of_bits(bits);
        let p = integer_params(n, &paper);
        println!(
            "{:>5} {:>5} {:>4} {:>4} {:>3} {:>7.2} {:>7.2} {:>10.1} {:>10.1} {:>9.1}",
            bits,
            n,
            p.a,
            p.d,
            p.g,
            p.log2_b,
            p.log2_y,
            log2_time_integer(n, &paper),
            log2_time_asymptotic(n, &paper),
            log2_rho_ops(bits)
        );
    }

    println!("\n# Table 1b - the same schedule at searched integer parameters (a, d, g, B)");
    println!(
        "{:>5} {:>5} {:>4} {:>4} {:>3} {:>7} {:>7} {:>10} {:>10} {:>9}",
        "bits", "n", "a", "d", "g", "log2 B", "log2 Y", "log2 T", "rule 4.1", "log2 rho"
    );
    for bits in [16_u32, 24, 32, 48, 64, 96, 128, 160, 192, 256, 384, 448, 512, 768, 1024] {
        let n = n_of_bits(bits);
        let t = tuned_params(n, &paper);
        println!(
            "{:>5} {:>5} {:>4} {:>4} {:>3} {:>7.2} {:>7.2} {:>10.1} {:>10.1} {:>9.1}",
            bits, n, t.a, t.d, t.g, t.log2_b, t.log2_y, t.log2_t,
            log2_time_integer(n, &paper),
            log2_rho_ops(bits)
        );
    }

    println!("\n# Table 2 - the constant each structural lever would give");
    println!(
        "{:<20} {:>7} {:>7} {:>5} {:>6} {:>5} {:>8} {:>8} {:>7} {:>7} {:>7}",
        "lever", "e_outer", "e_local", "nu", "kappa", "rho", "alpha*", "c", "xover",
        "xover_i", "xover_t"
    );
    for l in levers() {
        let s = l.schedule;
        let xa = crossover_bits(&s, Form::Asymptotic, 8..8000);
        let xi = crossover_bits(&s, Form::Integer, 8..8000);
        let xt = crossover_bits(&s, Form::Tuned, 8..8000);
        println!(
            "{:<20} {:>7} {:>7} {:>5} {:>6} {:>5.2} {:>8.3} {:>8.4} {:>7} {:>7} {:>7}",
            l.id,
            s.e_outer,
            s.e_local,
            s.nu,
            s.kappa,
            s.rho(),
            s.optimal_alpha(),
            s.constant(),
            xa.map_or("none".to_string(), |b| b.to_string()),
            xi.map_or("none".to_string(), |b| b.to_string()),
            xt.map_or("none".to_string(), |b| b.to_string()),
        );
    }
    println!("\n# Table 2b - how each lever stands against the paper");
    for l in levers() {
        println!("{:<20} {:?}\n{:>21}{}\n{:>21}{}", l.id, l.status, "", l.what, "", l.source);
    }

    println!("\n# Table 3 - the constant needed to beat matched rho at a size");
    println!("{:>5} {:>6} {:>8} {:>12} {:>14}", "bits", "n", "X_n", "c needed", "e_local/rho");
    for bits in [32_u32, 48, 64, 79, 96, 112, 128, 131, 160, 192, 224, 256, 384, 448, 512] {
        let c = required_constant(bits);
        println!(
            "{:>5} {:>6} {:>8.2} {:>12.4} {:>14.4}",
            bits,
            n_of_bits(bits),
            x_n(n_of_bits(bits)),
            c,
            c * c / 4.0
        );
    }

    println!("\n# Table 3b - option sets of the trunk lattice with c strictly below sqrt 6");
    println!(
        "{:>4} {:>8} {:>8} {:>7} {:>7} {:>7}  options changed (trunk names)",
        "axes", "e_outer", "e_local", "nu", "c", "xover"
    );
    let sqrt6 = 6.0_f64.sqrt();
    for o in options_below(sqrt6) {
        let s = o.schedule();
        println!(
            "{:>4} {:>8} {:>8} {:>7} {:>7.4} {:>7}  {}",
            o.changed_axes(),
            s.e_outer,
            s.e_local,
            s.nu,
            s.constant(),
            crossover_bits(&s, Form::Asymptotic, 8..8000)
                .map_or("none".to_string(), |b| b.to_string()),
            o.changed_names().join(" + ")
        );
    }
    println!(
        "({} of {} lattice cells are strictly below sqrt 6 = {:.4}; the paper's cell is {:.4}.\n\
         One-axis changes reach at best exactly sqrt 6, and that one is smooth-cutoffs.)",
        options_below(sqrt6).len(),
        all_options().len(),
        sqrt6,
        Options::PAPER.schedule().constant()
    );

    println!("\n# Table 4 - c as a function of e_local and rho (e_outer = 10)");
    print!("{:>9}", "e_local\\rho");
    for rho in [1.0_f64, 1.5, 2.0, 3.0, 4.0, 6.0, 8.0] {
        print!(" {rho:>7.1}");
    }
    println!();
    for e_local in [6.0_f64, 5.0, 4.0, 3.0, 2.0, 1.0] {
        print!("{e_local:>9.1}");
        for nu in [1.0_f64, 1.5, 2.0, 3.0, 4.0, 6.0, 8.0] {
            let s = Schedule { e_local, nu, ..paper };
            print!(" {:>7.4}", s.constant());
        }
        println!();
    }
    println!(
        "\n(e_outer = 10 binds wherever e_local < 5, which is why the row for\n\
         e_local = 1 is not 2*sqrt(1/rho).)"
    );
}

/// Machine-readable rows for the study's figure script, which plots recorded
/// values only. Three blocks, each prefixed by its name.
fn emit_tsv() {
    let paper = Schedule::PAPER;
    println!("#block\tbits\tn\tlog2_rho\tlog2_T_integer\tlog2_T_asym\tlog2_T_tuned");
    for bits in 16..=1200_u32 {
        let n = n_of_bits(bits);
        println!(
            "size\t{bits}\t{n}\t{:.6}\t{:.6}\t{:.6}\t{:.6}",
            log2_rho_ops(bits),
            log2_time_integer(n, &paper),
            log2_time_asymptotic(n, &paper),
            tuned_params(n, &paper).log2_t
        );
    }
    println!("#block\tid\te_outer\te_local\tnu\tkappa\trho\talpha\tc\txover_asym\txover_int\txover_tuned\tstatus\twhat\tsource");
    for l in levers() {
        let s = l.schedule;
        println!(
            "lever\t{}\t{}\t{}\t{}\t{}\t{:.4}\t{:.6}\t{:.6}\t{}\t{}\t{}\t{:?}\t{}\t{}",
            l.id,
            s.e_outer,
            s.e_local,
            s.nu,
            s.kappa,
            s.rho(),
            s.optimal_alpha(),
            s.constant(),
            crossover_bits(&s, Form::Asymptotic, 8..8000).map_or(-1, i64::from),
            crossover_bits(&s, Form::Integer, 8..8000).map_or(-1, i64::from),
            crossover_bits(&s, Form::Tuned, 8..8000).map_or(-1, i64::from),
            l.status,
            l.what,
            l.source
        );
    }
    println!("#block\te_local\trho\tc\txover_asym");
    let mut e_local = 10.0_f64;
    while e_local >= 0.5 {
        let mut rho = 0.5_f64;
        while rho <= 8.0 + 1e-9 {
            let s = Schedule { e_local, nu: rho, ..paper };
            println!(
                "grid\t{e_local:.2}\t{rho:.2}\t{:.6}\t{}",
                s.constant(),
                crossover_bits(&s, Form::Asymptotic, 8..8000).map_or(-1, i64::from)
            );
            rho += 0.125;
        }
        e_local -= 0.125;
    }
    println!("#block\tbits\tc_required");
    for bits in 16..=1200_u32 {
        println!("required\t{bits}\t{:.6}", required_constant(bits));
    }
}
