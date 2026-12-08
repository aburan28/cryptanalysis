//! Exact three-point lookup against an existing fixed ECC2K-130 pair table.
//!
//! The database is opened read-only and checked before use. A long-lived
//! SQLite read transaction may delay a concurrent writer using rollback-journal
//! mode; callers should use the campaign's single-writer coordination.

use std::path::Path;

use num_bigint::BigUint;
use num_traits::{One, Zero};
use rusqlite::Connection;
use sha3::{
    digest::{ExtendableOutput, Update, XofReader},
    Shake256,
};

use crate::binary_ecc::{curve::point_neg, BinaryPoint};
use crate::cryptanalysis::ecc2k130_checkpoint::{open_ecc2k130, VerifiedCampaign};
use crate::cryptanalysis::ecc2k130_index_calculus::CheckpointBasis;
use crate::cryptanalysis::koblitz_index_calculus::KoblitzCurve;

/// A complete, checked pair-table snapshot for repeated exact lookups.
pub struct PairDecomposer {
    campaign: VerifiedCampaign,
}

/// The two durable probe streams used by the fixed challenge campaign.
#[derive(Clone, Copy, Debug)]
pub enum ProbeStream {
    Precompute,
    Target,
}

/// A deterministic query and its public linear coefficients.
pub struct Probe {
    pub a: BigUint,
    pub b: BigUint,
    pub point: BinaryPoint,
}

impl PairDecomposer {
    /// Check the campaign and hold the resulting read-only snapshot open.
    /// A partially built table is rejected because it cannot give a complete
    /// negative answer.
    pub fn open(path: &Path) -> Result<Self, String> {
        let campaign = open_ecc2k130(path)?;
        if campaign.cursor.i != campaign.points.len() {
            return Err(
                "pair table is incomplete; complete pair generation before searching".into(),
            );
        }
        Ok(Self { campaign })
    }

    /// Resolve a witness index in the checkpoint's factor-base ordering.
    pub fn point(&self, index: usize) -> Option<&BinaryPoint> {
        self.campaign.points.get(index)
    }

    /// Recreate a stream's query from its durable counter. The caller must
    /// persist the counter and any resulting relation atomically.
    pub fn probe(&self, stream: ProbeStream, number: u64) -> Result<Probe, String> {
        make_probe(
            &self.campaign.curve,
            &self.campaign.target,
            &self.campaign.identity,
            stream,
            number,
        )
    }

    /// Return indices of a proper three-point decomposition, if one exists.
    /// Every returned witness is recomputed using the curve group law.
    pub fn decompose(&self, target: &BinaryPoint) -> Result<Option<[usize; 3]>, String> {
        find_in_snapshot(
            &self.campaign.db,
            &self.campaign.curve,
            &self.campaign.basis,
            &self.campaign.points,
            &self.campaign.inverse,
            target,
        )
    }
}

fn make_probe(
    curve: &KoblitzCurve,
    target: &BinaryPoint,
    identity: &str,
    stream: ProbeStream,
    number: u64,
) -> Result<Probe, String> {
    let name = match stream {
        ProbeStream::Precompute => "precompute",
        ProbeStream::Target => "target:ecc2k-130",
    };
    let prime = &curve.subgroup_order;
    let bits = prime.bits();
    let size = bits.div_ceil(8) as usize;
    let mask = (BigUint::one() << bits) - BigUint::one();
    let scalar = |label: &str| -> Result<BigUint, String> {
        let mut counter = 0u64;
        loop {
            let input = serde_json::to_vec(&(
                "fixed-koblitz-ic-v1",
                identity,
                name,
                number,
                label,
                counter,
            ))
            .map_err(|e| e.to_string())?;
            let mut hash = Shake256::default();
            hash.update(&input);
            let mut reader = hash.finalize_xof();
            let mut bytes = vec![0; size];
            reader.read(&mut bytes);
            let value = BigUint::from_bytes_be(&bytes) & &mask;
            if !value.is_zero() && &value < prime {
                return Ok(value);
            }
            counter = counter
                .checked_add(1)
                .ok_or("probe rejection counter exhausted")?;
        }
    };
    let a = scalar("a")?;
    let b = match stream {
        ProbeStream::Precompute => BigUint::zero(),
        ProbeStream::Target => scalar("b")?,
    };
    let mut point = curve.mul(curve.generator(), &a);
    if !b.is_zero() {
        point = curve.add(&point, &curve.mul(target, &b));
    }
    Ok(Probe { a, b, point })
}

fn find_in_snapshot(
    db: &Connection,
    curve: &KoblitzCurve,
    basis: &CheckpointBasis,
    points: &[BinaryPoint],
    inverse: &[usize],
    target: &BinaryPoint,
) -> Result<Option<[usize; 3]>, String> {
    if *target == BinaryPoint::Infinity {
        return Ok(None);
    }
    if !curve.curve.is_on_curve(target) {
        return Err("decomposition target is not on the curve".into());
    }
    if inverse.len() != points.len()
        || inverse
            .iter()
            .enumerate()
            .any(|(i, &j)| j >= points.len() || inverse[j] != i)
    {
        return Err("invalid factor-base inverse index".into());
    }
    let mut query = db
        .prepare("SELECT first,second FROM pairs WHERE point=?1 ORDER BY serial")
        .map_err(|e| format!("prepare pair lookup: {e}"))?;
    for (first, point) in points.iter().enumerate() {
        let residual = curve.add(target, &point_neg(point));
        if residual == BinaryPoint::Infinity {
            continue;
        }
        let key = basis.point_key(&residual)?;
        let mut rows = query
            .query([key])
            .map_err(|e| format!("pair lookup: {e}"))?;
        while let Some(row) = rows.next().map_err(|e| format!("pair lookup: {e}"))? {
            let i: usize = row.get(0).map_err(|e| format!("pair index: {e}"))?;
            let j: usize = row.get(1).map_err(|e| format!("pair index: {e}"))?;
            if i >= points.len() || j >= points.len() || i > j {
                return Err("pair lookup returned invalid indices".into());
            }
            if curve.add(&points[i], &points[j]) != residual {
                return Err("pair lookup record does not match its point sum".into());
            }
            if inverse[first] == i || inverse[first] == j || inverse[i] == j {
                continue;
            }
            let witness = [first, i, j];
            if curve.add(point, &curve.add(&points[i], &points[j])) != *target {
                return Err("pair witness failed curve verification".into());
            }
            return Ok(Some(witness));
        }
    }
    Ok(None)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cryptanalysis::ecc2k130_index_calculus;
    use num_bigint::BigUint;

    #[test]
    fn deterministic_probes_match_existing_python_campaign() {
        let curve = ecc2k130_index_calculus::curve().unwrap();
        let target = ecc2k130_index_calculus::target(&curve).unwrap();
        let basis = CheckpointBasis::new().unwrap();
        let id = "085dcd7df25069494eb1406c78178c3523fa4184b95cf3b8cf8d3f8abd816c71";
        let cases = [
            (ProbeStream::Precompute, "255755778590129666614321833682154058022", "0", "2cc8f45f0ae847ad68edb90655e3df775aeefbc7aa609db716b5e21750fa2f1334:a8cf1bf46c2c6b265ff9672fd61f5424242af86bf4e69ffa64d634362fd8f3150"),
            (ProbeStream::Target, "254830449246034652607923322817629792691", "576647359630345989692092331097842608358", "2873732de6e1add4f75797b4ea5c12264264483a572de9eaef2bb58767b4cece14:74de74f380642fa4fcc242929d45c4d6db6b23a2b94942433f25f42601cf2e7b2e"),
        ];
        for (stream, a, b, key) in cases {
            let probe = make_probe(&curve, &target, id, stream, 0).unwrap();
            assert_eq!(probe.a.to_string(), a);
            assert_eq!(probe.b.to_string(), b);
            assert_eq!(basis.point_key(&probe.point).unwrap(), key);
        }
    }

    #[test]
    fn finds_and_checks_witness_and_rejects_bad_rows() {
        let curve = ecc2k130_index_calculus::curve().unwrap();
        let basis = CheckpointBasis::new().unwrap();
        let g = curve.generator().clone();
        let two = curve.mul(&g, &BigUint::from(2u8));
        let three = curve.mul(&g, &BigUint::from(3u8));
        let points = vec![
            g.clone(),
            two.clone(),
            three.clone(),
            point_neg(&g),
            point_neg(&two),
            point_neg(&three),
        ];
        let inverse = [3, 4, 5, 0, 1, 2];
        let db = Connection::open_in_memory().unwrap();
        db.execute_batch("CREATE TABLE pairs (serial INTEGER PRIMARY KEY, point TEXT, first INTEGER, second INTEGER); CREATE INDEX pair_lookup ON pairs(point);").unwrap();
        let sum = curve.add(&two, &three);
        let key = basis.point_key(&sum).unwrap();
        db.execute("INSERT INTO pairs VALUES (0,?1,1,2)", [&key])
            .unwrap();
        let target = curve.add(&g, &sum);
        assert_eq!(
            find_in_snapshot(&db, &curve, &basis, &points, &inverse, &target).unwrap(),
            Some([0, 1, 2])
        );
        db.execute("UPDATE pairs SET first=0, second=0", [])
            .unwrap();
        assert!(find_in_snapshot(&db, &curve, &basis, &points, &inverse, &target).is_err());
        db.execute("DELETE FROM pairs", []).unwrap();
        assert_eq!(
            find_in_snapshot(&db, &curve, &basis, &points, &inverse, &target).unwrap(),
            None
        );
        let key = basis.point_key(&g).unwrap();
        db.execute("INSERT INTO pairs VALUES (1,?1,1,3)", [&key])
            .unwrap();
        assert_eq!(
            find_in_snapshot(&db, &curve, &basis, &points, &inverse, &two).unwrap(),
            None
        );
    }

    #[test]
    fn agrees_with_exhaustive_proper_sum_oracle() {
        let curve = ecc2k130_index_calculus::curve().unwrap();
        let basis = CheckpointBasis::new().unwrap();
        let g = curve.generator().clone();
        let two = curve.mul(&g, &BigUint::from(2u8));
        let three = curve.mul(&g, &BigUint::from(3u8));
        let points = vec![
            g.clone(),
            two.clone(),
            three.clone(),
            point_neg(&g),
            point_neg(&two),
            point_neg(&three),
        ];
        let inverse = [3, 4, 5, 0, 1, 2];
        let db = Connection::open_in_memory().unwrap();
        db.execute_batch("CREATE TABLE pairs (serial INTEGER PRIMARY KEY, point TEXT, first INTEGER, second INTEGER); CREATE INDEX pair_lookup ON pairs(point);").unwrap();
        let mut serial = 0;
        for i in 0..points.len() {
            for j in i..points.len() {
                if inverse[i] == j {
                    continue;
                }
                let key = basis.point_key(&curve.add(&points[i], &points[j])).unwrap();
                db.execute(
                    "INSERT INTO pairs VALUES (?1,?2,?3,?4)",
                    rusqlite::params![serial, key, i, j],
                )
                .unwrap();
                serial += 1;
            }
        }
        let mut sums = Vec::new();
        for i in 0..points.len() {
            for j in 0..points.len() {
                for k in 0..points.len() {
                    if inverse[i] != j && inverse[i] != k && inverse[j] != k {
                        sums.push(curve.add(&points[i], &curve.add(&points[j], &points[k])));
                    }
                }
            }
        }
        for scalar in 1..=10u8 {
            let target = curve.mul(&g, &BigUint::from(scalar));
            let found = find_in_snapshot(&db, &curve, &basis, &points, &inverse, &target).unwrap();
            assert_eq!(found.is_some(), sums.contains(&target), "scalar {scalar}");
        }
    }
}
