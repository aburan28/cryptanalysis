use prime_field_auxiliary_ic::{BatchScratch, Curve, Point};
use std::collections::HashMap;
use std::hash::{BuildHasherDefault, Hasher};
use std::time::Instant;

const N: u64 = 2_147_505_293;
const B: usize = 195;
const CHUNK: usize = 16_384;
const TARGETS: [(u64, u64); 5] = [
    (1_767_503_692, 244_402_461),
    (686_106_551, 2_137_700_595),
    (949_616_523, 2_050_168_716),
    (1_568_678_311, 615_355_077),
    (2_146_214_436, 1_536_824_028),
];

#[derive(Default)]
struct KeyHasher(u64);
impl Hasher for KeyHasher {
    fn write(&mut self, bytes: &[u8]) {
        for &b in bytes {
            self.0 = self.0.wrapping_mul(0x100000001b3).wrapping_add(u64::from(b));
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
    fn finish(&self) -> u64 { self.0 }
}
type Table = HashMap<u64, u32, BuildHasherDefault<KeyHasher>>;

fn key(point: Option<Point>) -> u64 { point.map_or(u64::MAX, Point::x) }
fn pack(i: usize, j: usize, k: usize, neg_j: bool, neg_k: bool) -> u32 {
    (i as u32) | ((j as u32) << 8) | ((k as u32) << 16)
        | (u32::from(neg_j) << 24) | (u32::from(neg_k) << 25)
}

fn flush(
    curve: Curve<31>, table: &mut Table, left: &mut Vec<Option<Point>>,
    right: &mut Vec<Option<Point>>, payload: &mut Vec<u32>, scratch: &mut BatchScratch,
) {
    curve.batch_add_assume_valid(left, right, scratch).unwrap();
    for (&point, &word) in left.iter().zip(payload.iter()) {
        table.entry(key(point)).or_insert(word);
    }
    left.clear();
    right.clear();
    payload.clear();
}

fn signed(curve: Curve<31>, point: Point, negative: bool) -> Point {
    if negative { curve.negate(point).unwrap() } else { point }
}

fn main() {
    let started = Instant::now();
    let curve = Curve::<31>::new(2, 14).unwrap();
    let g = curve.point(1, 814_455_902).unwrap();
    assert_eq!(curve.mul(Some(g), N).unwrap(), None);
    let roots: Vec<_> = (0..curve.modulus())
        .filter(|&x| curve.lift_x(x).unwrap().is_some()).take(B).collect();
    let base = prime_field_auxiliary_ic::FactorBase::without_maps(curve, &roots).unwrap();
    let points = base.representatives();
    assert_eq!(points.len(), B);
    let mut table = Table::with_capacity_and_hasher(5_100_000, BuildHasherDefault::default());
    let mut left = Vec::with_capacity(CHUNK);
    let mut right = Vec::with_capacity(CHUNK);
    let mut payload = Vec::with_capacity(CHUNK);
    let mut scratch = BatchScratch::default();
    let mut attempted = 0u64;
    for i in 0..B {
        for j in i..B {
            for neg_j in [false, true] {
                let pair = curve.add(Some(points[i]), Some(signed(curve, points[j], neg_j))).unwrap();
                for k in j..B {
                    for neg_k in [false, true] {
                        left.push(pair);
                        right.push(Some(signed(curve, points[k], neg_k)));
                        payload.push(pack(i, j, k, neg_j, neg_k));
                        attempted += 1;
                        if left.len() == CHUNK {
                            flush(curve, &mut table, &mut left, &mut right, &mut payload, &mut scratch);
                        }
                    }
                }
            }
        }
    }
    if !left.is_empty() {
        flush(curve, &mut table, &mut left, &mut right, &mut payload, &mut scratch);
    }
    let build_ns = started.elapsed().as_nanos();

    let mut outer = Vec::with_capacity(B * 2);
    let mut minus = Vec::with_capacity(B * 2);
    for (i, &point) in points.iter().enumerate() {
        outer.push((i, false, point));
        minus.push(Some(curve.negate(point).unwrap()));
        outer.push((i, true, curve.negate(point).unwrap()));
        minus.push(Some(point));
    }
    let mut residuals = vec![None; B * 2];
    let mut probe_scratch = BatchScratch::default();
    let mut hits = 0u64;
    let mut witness_digest = 14_695_981_039_346_656_037u64;
    let probe_start = Instant::now();
    for &(qx, qy) in &TARGETS {
        let q = curve.point(qx, qy).unwrap();
        for shift in 0..64u64 {
            let target = curve.add(Some(q), curve.mul(Some(g), shift).unwrap()).unwrap();
            curve.batch_add_paired_x_assume_valid(target, &minus, &mut residuals, &mut probe_scratch).unwrap();
            for (slot, &residual) in residuals.iter().enumerate() {
                let Some(&word) = table.get(&key(residual)) else { continue };
                let i = (word & 255) as usize;
                let j = ((word >> 8) & 255) as usize;
                let k = ((word >> 16) & 255) as usize;
                let neg_j = word & (1 << 24) != 0;
                let neg_k = word & (1 << 25) != 0;
                let triple = curve.add(
                    curve.add(Some(points[i]), Some(signed(curve, points[j], neg_j))).unwrap(),
                    Some(signed(curve, points[k], neg_k)),
                ).unwrap();
                let flip = triple != residual;
                assert_eq!(key(triple), key(residual));
                let terms = [(i, flip), (j, neg_j ^ flip), (k, neg_k ^ flip),
                             (outer[slot].0, outer[slot].1)];
                let cancelling = terms.iter().enumerate().any(|(a, &(idx, sign))| {
                    terms[a + 1..].iter().any(|&(other_idx, other_sign)| idx == other_idx && sign != other_sign)
                });
                if cancelling { continue; }
                let oriented = if flip { triple.map(|p| curve.negate(p).unwrap()) } else { triple };
                assert_eq!(oriented, residual);
                assert_eq!(curve.add(oriented, Some(outer[slot].2)).unwrap(), target);
                hits += 1;
                for &(idx, sign) in &terms {
                    witness_digest = (witness_digest ^ ((idx as u64) << 1 | u64::from(sign)))
                        .wrapping_mul(1_099_511_628_211);
                }
                break;
            }
        }
    }
    let probe_ns = probe_start.elapsed().as_nanos();
    println!("{{\"schema\":\"m31-three-one-pilot/v1\",\"attempted\":{attempted},\"entries\":{},\"build_ns\":{build_ns},\"probe_ns\":{probe_ns},\"queries\":320,\"hits\":{hits},\"witness_digest\":{witness_digest},\"total_ns\":{}}}", table.len(), started.elapsed().as_nanos());
}
