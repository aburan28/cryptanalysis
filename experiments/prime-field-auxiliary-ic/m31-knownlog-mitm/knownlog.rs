use prime_field_auxiliary_ic::{Curve, FactorBase, PairIndex};
use std::time::Instant;

const ORDER: u64 = 2_147_505_293;
const MAX_SHIFTS: u64 = 64;

fn next(state: &mut u64) -> u64 {
    *state = state.wrapping_add(0x9e37_79b9_7f4a_7c15);
    let mut z = *state;
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    z ^ (z >> 31)
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    assert_eq!(args.len(), 6, "usage: knownlog qx qy basis_seed columns max_shifts");
    let qx: u64 = args[1].parse().unwrap();
    let qy: u64 = args[2].parse().unwrap();
    let basis_seed: u64 = args[3].parse().unwrap();
    let columns: usize = args[4].parse().unwrap();
    let max_shifts: u64 = args[5].parse().unwrap();
    assert!((1..=256).contains(&columns) && max_shifts <= MAX_SHIFTS);
    let started = Instant::now();
    let c = Curve::<31>::new(2, 14).unwrap();
    let g = c.point(1, 814_455_902).unwrap();
    let q = c.point(qx, qy).unwrap();
    let mut state = basis_seed;
    let mut roots = Vec::with_capacity(columns);
    let mut known = std::collections::HashMap::with_capacity(columns * 2);
    let mut seen = std::collections::HashSet::with_capacity(columns * 2);
    while roots.len() < columns {
        let scalar = 1 + next(&mut state) % (ORDER - 1);
        let point = c.mul(Some(g), scalar).unwrap().unwrap();
        if seen.insert(point.x()) {
            roots.push(point.x());
            known.insert(point.x(), (scalar, point));
        }
    }
    let base = FactorBase::without_maps(c, &roots).unwrap();
    let base_scalars: Vec<u64> = base.representatives().iter().map(|rep| {
        let (k, point) = known.get(&rep.x()).unwrap();
        if rep == point { *k } else {
            assert_eq!(*rep, c.negate(*point).unwrap());
            ORDER - *k
        }
    }).collect();
    let basis_ns = started.elapsed().as_nanos();
    let index = PairIndex::new_with_bitmap_bits(&base, 65_536, 16_384, 22).unwrap();
    let index_ns = started.elapsed().as_nanos() - basis_ns;
    let mut workspace = index.workspace();
    let mut shifted = Some(q);
    for shift in 0..max_shifts {
        let relation = match shifted {
            None => None,
            Some(point) => index.decompose(4, point, &mut workspace).unwrap(),
        };
        if shifted.is_none() || relation.is_some() {
            let mut sum = 0u64;
            if let Some(row) = relation {
                for term in row.summands() {
                    let k = base_scalars[term.index];
                    let signed = if term.negative { ORDER - k } else { k };
                    sum = (sum + signed) % ORDER;
                }
            }
            let scalar = (sum + ORDER - shift % ORDER) % ORDER;
            assert_eq!(c.mul(Some(g), scalar).unwrap(), Some(q));
            let witness = relation.map(|row| row.summands().iter()
                .map(|term| {
                    let p = base.representatives()[term.index];
                    format!("[{},{},{},{},{}]", term.index, p.x(), p.y(),
                        base_scalars[term.index], u8::from(term.negative))
                })
                .collect::<Vec<_>>().join(","));
            println!("{{\"schema\":\"m31-knownlog-mitm/v1\",\"status\":\"solved\",\"Q\":[{qx},{qy}],\"basis_seed\":{basis_seed},\"columns\":{columns},\"scalar\":{scalar},\"shift\":{shift},\"witness\":[{}],\"queries\":{},\"basis_ns\":{basis_ns},\"index_ns\":{index_ns},\"total_ns\":{}}}",
                witness.unwrap_or_default(), shift + 1, started.elapsed().as_nanos());
            return;
        }
        shifted = c.add(shifted, Some(g)).unwrap();
    }
    println!("{{\"schema\":\"m31-knownlog-mitm/v1\",\"Q\":[{qx},{qy}],\"basis_seed\":{basis_seed},\"columns\":{columns},\"status\":\"bounded_unknown\",\"queries\":{max_shifts},\"basis_ns\":{basis_ns},\"index_ns\":{index_ns},\"total_ns\":{}}}", started.elapsed().as_nanos());
}
