//! Complete-group audit of individual power-cover labels.

use std::collections::HashMap;

use crate::ec::{Curve, Work, pow};

fn entropy(p: f64) -> f64 {
    if p == 0.0 || p == 1.0 {
        0.0
    } else {
        -p * p.log2() - (1.0 - p) * (1.0 - p).log2()
    }
}

pub fn run(field_p: u64, degree_override: Option<u64>) -> bool {
    let default_degree = match field_p {
        211 => 6,
        1009 => 9,
        10009 => 24,
        _ => {
            eprintln!("character-audit supports p=211, 1009, or 10009");
            return false;
        }
    };
    let degree = degree_override.unwrap_or(default_degree);
    if degree < 2 || (field_p - 1) % degree != 0 {
        eprintln!(
            "power degree must divide p-1={} and be at least 2",
            field_p - 1
        );
        return false;
    }
    let mut setup = Work::default();
    let curve = Curve::certified_fixture(field_p, &mut setup);
    let mut group_work = Work::default();
    let mut points = Vec::with_capacity(curve.q as usize);
    let mut current = None;
    for _ in 0..curve.q {
        points.push(current);
        current = curve.plus(current, curve.g, &mut group_work);
    }
    assert_eq!(current, None);
    let mut label_work = Work::default();
    let mut raw_labels = Vec::with_capacity(curve.q as usize);
    let mut selected = Vec::with_capacity(curve.q as usize);
    for point in &points {
        let label = match point {
            None => curve.p,
            Some(p) if p.x == 0 => 0,
            Some(p) => pow(p.x, (curve.p - 1) / degree, curve.p, &mut label_work),
        };
        selected.push(point.is_some() && (label == 0 || label == 1));
        raw_labels.push(label);
    }
    let selected_points = selected.iter().filter(|&&hit| hit).count() as u64;
    let mut values = raw_labels.clone();
    let mut sort_comparisons = 0_u64;
    values.sort_unstable_by(|a, b| {
        sort_comparisons += 1;
        a.cmp(b)
    });
    values.dedup();
    let mut ids = HashMap::new();
    for (index, &value) in values.iter().enumerate() {
        ids.insert(value, index);
    }
    let labels: Vec<usize> = raw_labels.iter().map(|v| ids[v]).collect();
    let label_classes = values.len();
    let mut buckets = vec![(0_u64, 0_u64); label_classes * label_classes];
    let q = curve.q as usize;
    for i in 1..q {
        for j in 1..q {
            let mut output = i + j;
            if output >= q {
                output -= q;
            }
            let bucket = labels[i] * label_classes + labels[j];
            buckets[bucket].0 += 1;
            buckets[bucket].1 += u64::from(selected[output]);
        }
    }
    let pairs = ((q - 1) * (q - 1)) as u64;
    let selected_pairs: u64 = buckets.iter().map(|&(_, hits)| hits).sum();
    assert_eq!(selected_pairs, selected_points * (curve.q - 2));
    let baseline = selected_pairs as f64 / pairs as f64;
    let mut mixed = 0_u64;
    let mut pure_selected = 0_u64;
    let mut pure_rejected = 0_u64;
    let mut nonempty = 0_u64;
    let mut best_rate = 0.0_f64;
    let mut high_pairs = 0_u64;
    let mut high_hits = 0_u64;
    let mut conditional_entropy = 0.0_f64;
    for &(count, hits) in &buckets {
        if count == 0 {
            continue;
        }
        nonempty += 1;
        if hits == 0 {
            pure_rejected += 1;
        } else if hits == count {
            pure_selected += 1;
        } else {
            mixed += 1;
        }
        let rate = hits as f64 / count as f64;
        best_rate = best_rate.max(rate);
        conditional_entropy += count as f64 / pairs as f64 * entropy(rate);
        if rate >= 2.0 * baseline {
            high_pairs += count;
            high_hits += hits;
        }
    }
    let information_bits = entropy(baseline) - conditional_entropy;
    let hit_coverage = if selected_pairs == 0 {
        0.0
    } else {
        high_hits as f64 / selected_pairs as f64
    };
    let mut total = setup;
    total += group_work;
    total += label_work;
    println!(
        "character_audit p={} q={} degree={degree} selected_group_points={selected_points} label_classes={label_classes} nonidentity_inputs={} ordered_pairs={pairs} selected_pairs={selected_pairs} baseline_hit_rate={baseline:.9} nonempty_label_pairs={nonempty} mixed_label_pairs={mixed} pure_selected_label_pairs={pure_selected} pure_rejected_label_pairs={pure_rejected} best_label_pair_hit_rate={best_rate:.9} best_density_gain={:.6} high_density_pair_fraction={:.9} high_density_hit_coverage={hit_coverage:.9} mutual_information_bits={information_bits:.9} group_point_cells={} label_copy_cells={} label_cells={} bucket_cells={} selected_scan_cells={} label_sort_comparisons={sort_comparisons} label_dedup_comparisons={} label_hash_inserts={} label_hash_probes={} bucket_updates={pairs} bucket_summary_scans={} entropy_evaluations={} group_work={group_work} label_work={label_work} setup_work={setup} total_work={total} scope=exact_complete_group_cover_character_audit",
        curve.p,
        curve.q,
        q - 1,
        best_rate / baseline,
        high_pairs as f64 / pairs as f64,
        points.capacity(),
        raw_labels.len(),
        labels.capacity(),
        buckets.capacity(),
        selected.len(),
        raw_labels.len() - 1,
        ids.len(),
        raw_labels.len(),
        buckets.len() * 2,
        nonempty + 1
    );
    true
}
