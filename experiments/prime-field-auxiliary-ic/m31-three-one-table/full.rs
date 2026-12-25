use prime_field_auxiliary_ic::{
    verify_multi_certificate, BatchScratch, Config, Curve, FactorBase, MultiSignedRelation,
    MultiSolveOutcome, PairIndex, Point, PreparedSolver, SignedTerm,
};
use std::collections::HashMap;
use std::hash::{BuildHasherDefault, Hasher};
use std::time::{Duration, Instant};

const N: u64 = 2_147_505_293;
const B: usize = 195;
const CHUNK: usize = 16_384;

#[derive(Default)]
struct KeyHasher(u64);
impl Hasher for KeyHasher {
    fn write(&mut self, bytes: &[u8]) {
        for &b in bytes {
            self.0 = self
                .0
                .wrapping_mul(0x100000001b3)
                .wrapping_add(u64::from(b));
        }
    }
    fn write_u64(&mut self, value: u64) {
        let mut x = value;
        x ^= x >> 30;
        x = x.wrapping_mul(0xbf58476d1ce4e5b9);
        x ^= x >> 27;
        x = x.wrapping_mul(0x94d049bb133111eb);
        self.0 = x ^ (x >> 31);
    }
    fn finish(&self) -> u64 {
        self.0
    }
}
type Table = HashMap<u64, u32, BuildHasherDefault<KeyHasher>>;
fn key(point: Option<Point>) -> u64 {
    point.map_or(u64::MAX, Point::x)
}
fn pack(i: usize, j: usize, k: usize, neg_j: bool, neg_k: bool) -> u32 {
    i as u32
        | ((j as u32) << 8)
        | ((k as u32) << 16)
        | (u32::from(neg_j) << 24)
        | (u32::from(neg_k) << 25)
}
fn signed(curve: Curve<31>, point: Point, negative: bool) -> Point {
    if negative {
        curve.negate(point).unwrap()
    } else {
        point
    }
}
fn flush(
    curve: Curve<31>,
    table: &mut Table,
    left: &mut Vec<Option<Point>>,
    right: &mut Vec<Option<Point>>,
    payload: &mut Vec<u32>,
    scratch: &mut BatchScratch,
) {
    curve.batch_add_assume_valid(left, right, scratch).unwrap();
    for (&point, &word) in left.iter().zip(payload.iter()) {
        table.entry(key(point)).or_insert(word);
    }
    left.clear();
    right.clear();
    payload.clear();
}
fn build(curve: Curve<31>, points: &[Point]) -> Table {
    let mut table = Table::with_capacity_and_hasher(5_100_000, BuildHasherDefault::default());
    let mut left = Vec::with_capacity(CHUNK);
    let mut right = Vec::with_capacity(CHUNK);
    let mut payload = Vec::with_capacity(CHUNK);
    let mut scratch = BatchScratch::default();
    for i in 0..B {
        for j in i..B {
            for neg_j in [false, true] {
                let pair = curve
                    .add(Some(points[i]), Some(signed(curve, points[j], neg_j)))
                    .unwrap();
                for k in j..B {
                    for neg_k in [false, true] {
                        left.push(pair);
                        right.push(Some(signed(curve, points[k], neg_k)));
                        payload.push(pack(i, j, k, neg_j, neg_k));
                        if left.len() == CHUNK {
                            flush(
                                curve,
                                &mut table,
                                &mut left,
                                &mut right,
                                &mut payload,
                                &mut scratch,
                            );
                        }
                    }
                }
            }
        }
    }
    if !left.is_empty() {
        flush(
            curve,
            &mut table,
            &mut left,
            &mut right,
            &mut payload,
            &mut scratch,
        );
    }
    table
}
fn main() {
    let args: Vec<_> = std::env::args().collect();
    assert_eq!(args.len(), 5, "usage: full control|three_one QX QY SEED");
    let mode = args[1].as_str();
    assert!(mode == "control" || mode == "three_one");
    let qx: u64 = args[2].parse().unwrap();
    let qy: u64 = args[3].parse().unwrap();
    let seed: u64 = args[4].parse().unwrap();
    let started = Instant::now();
    let curve = Curve::<31>::new(2, 14).unwrap();
    let g = curve.point(1, 814_455_902).unwrap();
    let q = curve.point(qx, qy).unwrap();
    let roots: Vec<_> = (0..curve.modulus())
        .filter(|&x| curve.lift_x(x).unwrap().is_some())
        .take(B)
        .collect();
    let base = FactorBase::without_maps(curve, &roots).unwrap();
    let prepared = PreparedSolver::new(&base, N, g).unwrap();
    let points = base.representatives();
    let setup_started = Instant::now();
    let mut lookups = 0u64;
    let mut hits = 0u64;
    let (entries, setup_ns, result) = if mode == "control" {
        let index = PairIndex::new(&base, 4_194_304, CHUNK).unwrap();
        let entries = index.stats().entries;
        let setup_ns = setup_started.elapsed().as_nanos();
        let config = Config {
            seed,
            max_queries: 100_000,
            walk_lanes: 64,
            max_duration: Some(Duration::from_secs(5)),
            ..Config::default()
        };
        let (result, _) = prepared.solve_multi_indexed(4, q, &config, &index).unwrap();
        (entries, setup_ns, result)
    } else {
        let table = build(curve, points);
        let setup_ns = setup_started.elapsed().as_nanos();
        let entries = table.len();
        let mut outer = Vec::with_capacity(B * 2);
        let mut minus = Vec::with_capacity(B * 2);
        for (i, &point) in points.iter().enumerate() {
            outer.push((i, false, point));
            minus.push(Some(curve.negate(point).unwrap()));
            outer.push((i, true, curve.negate(point).unwrap()));
            minus.push(Some(point));
        }
        let mut residuals = vec![None; B * 2];
        let mut scratch = BatchScratch::default();
        let config = Config {
            seed,
            max_queries: 100_000,
            walk_lanes: 64,
            max_duration: Some(Duration::from_secs(5)),
            ..Config::default()
        };
        let result = prepared
            .solve_multi_with_batch_decomposer(4, q, &config, |_, queries| {
                let mut rows = Vec::with_capacity(queries.len());
                for &query in queries {
                    let Some(query) = query else {
                        rows.push(None);
                        continue;
                    };
                    curve
                        .batch_add_paired_x_assume_valid(
                            Some(query),
                            &minus,
                            &mut residuals,
                            &mut scratch,
                        )
                        .unwrap();
                    let mut found = None;
                    for (slot, &residual) in residuals.iter().enumerate() {
                        lookups += 1;
                        let Some(&word) = table.get(&key(residual)) else {
                            continue;
                        };
                        let i = (word & 255) as usize;
                        let j = ((word >> 8) & 255) as usize;
                        let k = ((word >> 16) & 255) as usize;
                        let neg_j = word & (1 << 24) != 0;
                        let neg_k = word & (1 << 25) != 0;
                        let triple = curve
                            .add(
                                curve
                                    .add(Some(points[i]), Some(signed(curve, points[j], neg_j)))
                                    .unwrap(),
                                Some(signed(curve, points[k], neg_k)),
                            )
                            .unwrap();
                        let flip = triple != residual;
                        assert_eq!(key(triple), key(residual));
                        let terms = [
                            (i, flip),
                            (j, neg_j ^ flip),
                            (k, neg_k ^ flip),
                            (outer[slot].0, outer[slot].1),
                        ];
                        let cancelling = terms.iter().enumerate().any(|(a, &(idx, sign))| {
                            terms[a + 1..].iter().any(|&(other_idx, other_sign)| {
                                idx == other_idx && sign != other_sign
                            })
                        });
                        if cancelling {
                            continue;
                        }
                        let oriented = if flip {
                            triple.map(|p| curve.negate(p).unwrap())
                        } else {
                            triple
                        };
                        assert_eq!(oriented, residual);
                        assert_eq!(
                            curve.add(oriented, Some(outer[slot].2)).unwrap(),
                            Some(query)
                        );
                        let row: Vec<_> = terms
                            .into_iter()
                            .map(|(index, negative)| SignedTerm { index, negative })
                            .collect();
                        found = Some(MultiSignedRelation::new(&row).unwrap());
                        hits += 1;
                        break;
                    }
                    rows.push(found);
                }
                Ok(rows)
            })
            .unwrap();
        (entries, setup_ns, result)
    };
    match result {
        MultiSolveOutcome::Solved { certificate, stats } => {
            verify_multi_certificate(&base, &certificate).unwrap();
            assert_eq!(curve.mul(Some(g), certificate.scalar).unwrap(), Some(q));
            println!("{{\"mode\":\"{mode}\",\"status\":\"solved\",\"Q\":[{qx},{qy}],\"seed\":{seed},\"scalar\":{},\"queries\":{},\"relations\":{},\"rank\":{},\"entries\":{entries},\"setup_ns\":{setup_ns},\"lookups\":{lookups},\"hits\":{hits},\"total_ns\":{}}}", certificate.scalar, stats.queries, stats.relations, stats.matrix_rank, started.elapsed().as_nanos());
        }
        MultiSolveOutcome::Exhausted { reason, stats } => {
            println!("{{\"mode\":\"{mode}\",\"status\":\"exhausted\",\"reason\":\"{reason:?}\",\"Q\":[{qx},{qy}],\"seed\":{seed},\"queries\":{},\"relations\":{},\"rank\":{},\"entries\":{entries},\"setup_ns\":{setup_ns},\"lookups\":{lookups},\"hits\":{hits},\"total_ns\":{}}}", stats.queries, stats.relations, stats.matrix_rank, started.elapsed().as_nanos());
        }
    }
}
