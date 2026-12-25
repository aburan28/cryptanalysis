use std::{fmt::Write, fs, hint::black_box, time::Instant};

fn data() -> Vec<Vec<f64>> {
    include_str!("../table2.csv")
        .lines()
        .skip(1)
        .map(|row| row.split(',').map(|v| v.parse().unwrap()).collect())
        .collect()
}

struct Estimate {
    prob: f64,
    pkm: f64,
    degree: usize,
    vars: usize,
}
fn estimate(bits: f64, m: usize, s: usize) -> Estimate {
    let p = bits.exp2();
    let n = m as f64;
    let prob = (s as f64 / n).powi(m as i32) / p;
    let pkm = p * (1..=m).product::<usize>() as f64 / (s as f64).powi(m as i32 - 1);
    Estimate {
        prob,
        pkm,
        degree: s.div_ceil(m),
        vars: m + usize::from(m > 3),
    }
}

fn models(rows: &[Vec<f64>]) -> String {
    let mut csv=String::from("bits,m,ideal_size,reported_size,max_membership_degree,variables,equations,aps_probability,aps_trials,pkm_systems,rho_growth_from_11\n");
    for row in rows {
        let b = row[0];
        for m in 3..=5 {
            let s = row[2 * m - 3] as usize;
            let e = estimate(b, m, s);
            writeln!(
                csv,
                "{b},{m},{:.3},{s},{},{},{},{:.8},{:.3},{:.3},{:.4}",
                (b / m as f64).exp2(),
                e.degree,
                e.vars,
                e.vars + 1,
                e.prob,
                1. / e.prob,
                e.pkm,
                ((b - 11.) / 2.).exp2()
            )
            .unwrap();
        }
    }
    csv
}

fn chart(rows: &[Vec<f64>]) -> String {
    let mut svg = String::from(
        r#"<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 840 525" font-family="sans-serif" font-size="14" fill="rgb(35,53,72)">
 <rect width="840" height="525" fill="white"/>
 <text x="38" y="39" font-size="23" font-weight="bold">Growth from 11 bits</text>
 <text x="38" y="66">Table 2 timings relative to each series’ first value · logarithmic scale</text>"#,
    );
    for i in 0..=6 {
        let y = 440 - 55 * i;
        write!(svg,r##"<path d="M90 {y}H618" stroke="#d9e1e6"/><text x="80" y="{}" text-anchor="end">{}×</text>"##,y+5,10_u32.pow(i)).unwrap();
    }
    for i in 0..12 {
        write!(
            svg,
            r#"<text x="{}" y="465" text-anchor="middle">{}</text>"#,
            90 + 48 * i,
            11 + i
        )
        .unwrap();
    }
    for (j, (col, name, color)) in [
        (2, "APS 3 · full", "#00756c"),
        (4, "APS 4 · full", "#c14a13"),
        (6, "APS 5 · full", "#653aba"),
        (1, "PKM 3 · one system", "#195db9"),
        (0, "ρ · model", "#56626c"),
    ]
    .iter()
    .enumerate()
    {
        let mut points = String::new();
        for (i, row) in rows.iter().enumerate() {
            let ratio = if *col == 0 {
                ((row[0] - 11.) / 2.).exp2()
            } else {
                row[*col] / rows[0][*col]
            };
            write!(points, "{},{:.2} ", 90 + i * 48, 440. - 55. * ratio.log10()).unwrap();
        }
        let dash = if *col == 0 { "6 5" } else { "none" };
        write!(svg,r#"<polyline points="{points}" stroke="{color}" stroke-width="2.6" stroke-dasharray="{dash}" fill="none"/><text x="642" y="{}" fill="{color}" font-weight="bold">{name}</text>"#,150+j*32).unwrap();
    }
    svg.push_str(r#"<text x="354" y="493" text-anchor="middle">Field size in bits</text><text x="642" y="332">ρ assumes √p growth.</text></svg>"#);
    svg
}

// Independent synthetic workload: dense polynomials coupled in a ring.
fn evaluate(coeffs: &[Vec<f64>], x: &[f64], out: &mut [f64]) {
    for (i, c) in coeffs.iter().enumerate() {
        out[i] = c.iter().fold(0.0, |v, a| v * x[i] + a) + x[i] * x[(i + 1) % x.len()];
    }
}
fn benchmark() -> String {
    let mut csv =
        String::from("variables,equations,degree,batch_size,median_ns_per_system_evaluation\n");
    for n in [4, 8, 16, 64, 256, 1024] {
        for d in [4, 16, 64, 256, 1024] {
            let c: Vec<Vec<f64>> = (0..n)
                .map(|i| (0..=d).map(|k| 1. / (i + k + 1) as f64).collect())
                .collect();
            let x = vec![0.75; n];
            let mut out = vec![0.; n];
            let batch = (2_000_000usize / (n * (d + 1))).clamp(2, 10000);
            evaluate(&c, &x, &mut out);
            assert!(out.iter().all(|v| v.is_finite()));
            let mut samples = [0.; 7];
            for time in &mut samples {
                let start = Instant::now();
                for _ in 0..batch {
                    evaluate(black_box(&c), black_box(&x), black_box(&mut out));
                    black_box(&out);
                }
                *time = start.elapsed().as_secs_f64() * 1e9 / batch as f64;
            }
            samples.sort_by(f64::total_cmp);
            writeln!(csv, "{n},{n},{d},{batch},{:.2}", samples[3]).unwrap();
        }
    }
    csv
}
// Ordinary least squares on the published log2 times, one observation per bit size.
fn slope(rows: &[Vec<f64>], column: usize) -> f64 {
    let mean = rows.iter().map(|row| row[0]).sum::<f64>() / rows.len() as f64;
    let mut xy = 0.;
    let mut xx = 0.;
    for row in rows {
        let dx = row[0] - mean;
        xy += dx * row[column].log2();
        xx += dx * dx;
    }
    xy / xx
}

fn trends(rows: &[Vec<f64>]) -> String {
    let mut csv = String::from(
        "series,first_bit,last_bit,observations,log2_slope,factor_per_bit,rho_factor_per_bit,omit_one_min,omit_one_max\n",
    );
    for (name, column) in [
        ("aps3_full", 2),
        ("aps4_full", 4),
        ("aps5_full", 6),
        ("pkm3_system", 1),
    ] {
        for window in [rows, &rows[..6], &rows[6..]] {
            let beta = slope(window, column);
            let mut factors: Vec<_> = (0..window.len())
                .map(|omit| {
                    let mut subset = window.to_vec();
                    subset.remove(omit);
                    slope(&subset, column).exp2()
                })
                .collect();
            factors.sort_by(f64::total_cmp);
            writeln!(
                csv,
                "{name},{},{},{},{beta:.5},{:.5},{:.5},{:.5},{:.5}",
                window[0][0],
                window[window.len() - 1][0],
                window.len(),
                beta.exp2(),
                std::f64::consts::SQRT_2,
                factors[0],
                factors[factors.len() - 1]
            )
            .unwrap();
        }
    }
    csv
}

#[test]
fn recovers_square_root_growth() {
    let sample: Vec<_> = (11..=22)
        .map(|b| vec![b as f64, 7.0 * (b as f64 / 2.0).exp2()])
        .collect();
    assert!((slope(&sample, 1) - 0.5).abs() < 1e-12);
}

fn predict(history: &[Vec<f64>], column: usize, bit: f64) -> f64 {
    let beta = slope(history, column);
    let sum: f64 = history
        .iter()
        .map(|r| r[column].log2() + beta * (bit - r[0]))
        .sum();
    (sum / history.len() as f64).exp2()
}

fn validation(rows: &[Vec<f64>]) -> String {
    let mut csv = String::from("m,bits,model,observed,prediction,absolute_log2_error\n");
    for m in 3..=5 {
        let col = 2 * m - 4;
        for i in 6..rows.len() {
            let bit = rows[i][0];
            let y = rows[i][col];
            for (name, train) in [
                ("frozen", &rows[..6]),
                ("expanding", &rows[..i]),
                ("recent4", &rows[i - 4..i]),
            ] {
                let pred = predict(train, col, bit);
                writeln!(
                    csv,
                    "{m},{bit},{name},{y},{pred:.8},{:.8}",
                    (pred / y).log2().abs()
                )
                .unwrap();
            }
        }
    }
    csv
}

#[test]
fn prediction_uses_past_only() {
    let mut rows = data();
    let before = validation(&rows);
    rows[6][2] *= 2.;
    let after = validation(&rows);
    for (a, b) in before.lines().skip(1).zip(after.lines().skip(1)).take(3) {
        assert_eq!(a.split(',').nth(4), b.split(',').nth(4));
        assert_ne!(a.split(',').nth(3), b.split(',').nth(3));
    }
    assert_eq!(before.lines().count(), 55);
}

// Use the same 18 targets for every window length.
fn sensitivity(rows: &[Vec<f64>]) -> String {
    let mut csv = String::from("window,targets,geometric_mean_error_factor,worst_error_factor\n");
    for width in 2..=6 {
        let mut errors = Vec::new();
        for i in 6..rows.len() {
            for col in [2, 4, 6] {
                let y = predict(&rows[i - width..i], col, rows[i][0]);
                errors.push((y / rows[i][col]).log2().abs());
            }
        }
        let count = errors.len();
        let mean = errors.iter().sum::<f64>() / count as f64;
        let worst = errors.into_iter().fold(0., f64::max);
        writeln!(
            csv,
            "{width},{count},{:.6},{:.6}",
            mean.exp2(),
            worst.exp2()
        )
        .unwrap();
    }
    csv
}

#[test]
fn exponential_control_is_exact_for_every_window() {
    let rows: Vec<_> = (11..=22)
        .map(|i| {
            let mut row = vec![2f64.powi(i); 8];
            row[0] = i as f64;
            row
        })
        .collect();
    let report = sensitivity(&rows);
    assert_eq!(report.lines().count(), 6);
    assert!(report
        .lines()
        .skip(1)
        .all(|s| s.ends_with(",18,1.000000,1.000000")));
}

fn main() -> std::io::Result<()> {
    let rows = data();
    fs::create_dir_all("reports")?;
    fs::write("reports/windows.csv", sensitivity(&rows))?;
    fs::write("reports/validation.csv", validation(&rows))?;
    fs::write("reports/trends.csv", trends(&rows))?;
    fs::write("reports/model.csv", models(&rows))?;
    fs::write("reports/growth.svg", chart(&rows))?;
    fs::write("reports/synthetic.csv", benchmark())?;
    println!(
        "Wrote reports/windows.csv, reports/validation.csv, reports/trends.csv, reports/model.csv, reports/growth.svg and reports/synthetic.csv"
    );
    Ok(())
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn table() {
        let rows = data();
        assert_eq!(rows.len(), 12);
        for (i, r) in rows.iter().enumerate() {
            assert_eq!(r.len(), 8);
            assert_eq!(r[0], (11 + i) as f64);
        }
        assert_eq!(rows[11][2], 267.659);
        assert_eq!(models(&rows).lines().count(), 37);
    }
    #[test]
    fn ideal_case() {
        let e = estimate(12., 3, 16);
        assert!((1. / e.prob - 27.).abs() < 1e-9);
        assert_eq!(e.pkm, 96.);
        assert_eq!(e.degree, 6);
        assert_eq!(e.vars, 3);
    }
    #[test]
    fn split_system() {
        let e = estimate(20., 5, 16);
        assert_eq!(e.vars, 6);
        assert_eq!(e.degree, 4);
        assert!((1. / e.prob - 3125.).abs() < 1e-9);
    }
    #[test]
    fn ring() {
        let mut out = [0.; 2];
        evaluate(&[vec![1., 2., 3.], vec![2., 1.]], &[2., 3.], &mut out);
        assert_eq!(out, [17., 13.]);
    }
}
