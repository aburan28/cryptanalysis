//! Exact three-point lookup against an existing fixed ECC2K-130 pair table.
//!
//! The database is opened read-only and checked before use. A long-lived
//! SQLite read transaction may delay a concurrent writer using rollback-journal
//! mode; callers should use the campaign's single-writer coordination.

use std::path::Path;

use rusqlite::Connection;

use crate::binary_ecc::{curve::point_neg, BinaryPoint};
use crate::cryptanalysis::ecc2k130_checkpoint::{open_ecc2k130, VerifiedCampaign};
use crate::cryptanalysis::ecc2k130_index_calculus::CheckpointBasis;
use crate::cryptanalysis::koblitz_index_calculus::KoblitzCurve;

/// A complete, checked pair-table snapshot for repeated exact lookups.
pub struct PairDecomposer {
    campaign: VerifiedCampaign,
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
}
