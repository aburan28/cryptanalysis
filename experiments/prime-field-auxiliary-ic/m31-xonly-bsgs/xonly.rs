use prime_field_auxiliary_ic::{BatchScratch, Curve, Point};
use std::{collections::HashMap, time::Instant};

const ORDER: u64 = 2_147_505_293;
const WIDTH: usize = 64;
const M: usize = 46_342; // ceil(sqrt(ORDER))

fn xkey(point: Option<Point>) -> u64 {
    point.map_or(u64::MAX, Point::x)
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    assert_eq!(args.len(), 3, "usage: bsgs qx qy");
    let qx: u64 = args[1].parse().unwrap();
    let qy: u64 = args[2].parse().unwrap();
    let started = Instant::now();
    let c = Curve::<31>::new(2, 14).unwrap();
    let g = c.point(1, 814_455_902).unwrap();
    let q = c.point(qx, qy).unwrap();
    assert!((M as u64 - 1).pow(2) < ORDER && (M as u64).pow(2) >= ORDER);

    let mut baby: HashMap<u64, u32> = HashMap::with_capacity(M * 2);
    let mut lanes: Vec<Option<Point>> = (0..WIDTH)
        .map(|j| c.mul(Some(g), j as u64).unwrap()).collect();
    let stride = c.mul(Some(g), WIDTH as u64).unwrap();
    let steps = vec![stride; WIDTH];
    let mut scratch = BatchScratch::default();
    for block in 0..M.div_ceil(WIDTH) {
        for (lane, point) in lanes.iter().enumerate() {
            let j = block * WIDTH + lane;
            if j < M { baby.entry(xkey(*point)).or_insert(j as u32); }
        }
        if (block + 1) * WIDTH < M {
            c.batch_add_assume_valid(&mut lanes, &steps, &mut scratch).unwrap();
        }
    }
    assert_eq!(baby.len(), M);
    let baby_ns = started.elapsed().as_nanos();

    let negative_m = c.negate(c.mul(Some(g), M as u64).unwrap().unwrap()).unwrap();
    let mut giants: Vec<Option<Point>> = (0..WIDTH).map(|lane| {
        let offset = c.mul(Some(negative_m), lane as u64).unwrap();
        c.add(Some(q), offset).unwrap()
    }).collect();
    let giant_stride = c.mul(Some(negative_m), WIDTH as u64).unwrap();
    let giant_steps = vec![giant_stride; WIDTH];
    for block in 0..M.div_ceil(WIDTH) {
        for (lane, point) in giants.iter().enumerate() {
            let i = block * WIDTH + lane;
            if i >= M { break; }
            if let Some(&j) = baby.get(&xkey(*point)) {
                let matched = c.mul(Some(g), u64::from(j)).unwrap();
                let plus = *point == matched;
                let minus = *point == matched.map(|p| c.negate(p).unwrap());
                assert!(plus || minus, "x match must be a point or its inverse");
                let baby_log = if plus { u64::from(j) } else { ORDER - u64::from(j) };
                let scalar = ((i as u64) * (M as u64) + baby_log) % ORDER;
                assert_eq!(c.mul(Some(g), scalar).unwrap(), Some(q));
                println!("{{\"schema\":\"m31-xonly-bsgs/v1\",\"status\":\"solved\",\"Q\":[{qx},{qy}],\"scalar\":{scalar},\"giant_index\":{i},\"baby_index\":{j},\"baby_sign\":{},\"baby_ns\":{baby_ns},\"total_ns\":{}}}", if plus { 1 } else { -1 }, started.elapsed().as_nanos());
                return;
            }
        }
        if (block + 1) * WIDTH < M {
            c.batch_add_assume_valid(&mut giants, &giant_steps, &mut scratch).unwrap();
        }
    }
    panic!("BSGS bound must cover every scalar in the claimed group");
}
