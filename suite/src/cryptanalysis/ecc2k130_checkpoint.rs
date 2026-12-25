//! Read and validate the fixed campaign's persisted pair checkpoint.
//!
//! This reader takes a consistent SQLite snapshot and never modifies the
//! campaign. The caller supplies the independently reconstructed factor-base
//! identity and inverse-point index for checking omitted inverse pairs.

use super::ecc2k130_index_calculus::CheckpointBasis;
use super::koblitz_index_calculus::KoblitzCurve;
use crate::binary_ecc::BinaryPoint;
use rusqlite::{Connection, OpenFlags, OptionalExtension};
use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};
use std::path::Path;

#[derive(Clone, Debug, Deserialize, Serialize, PartialEq, Eq)]
pub struct PairCursor {
    pub i: usize,
    pub j: usize,
    pub serial: u64,
    pub hash: String,
}

/// A checked point-key row from the existing campaign.
#[derive(Debug, PartialEq, Eq)]
pub struct PairRow {
    pub serial: u64,
    pub point: String,
    pub first: usize,
    pub second: usize,
}

/// A validated, read-only snapshot. Keeping the transaction open ensures that
/// lookups see the same records that were checked during construction.
pub(crate) struct VerifiedCampaign {
    pub(crate) db: Connection,
    pub(crate) curve: KoblitzCurve,
    pub(crate) basis: CheckpointBasis,
    pub(crate) target: BinaryPoint,
    pub(crate) identity: String,
    pub(crate) points: Vec<BinaryPoint>,
    pub(crate) inverse: Vec<usize>,
    pub(crate) cursor: PairCursor,
}

pub(crate) struct NativeProfile {
    pub(crate) curve: KoblitzCurve,
    pub(crate) basis: CheckpointBasis,
    pub(crate) target: BinaryPoint,
    pub(crate) identity: String,
    pub(crate) base_hash: String,
    pub(crate) points: Vec<BinaryPoint>,
    pub(crate) inverse: Vec<usize>,
    pub(crate) representatives: Vec<BinaryPoint>,
    pub(crate) parameters: serde_json::Value,
}

/// Reconstruct the published ECC2K-130 factor base and validate an existing
/// fixed campaign against it. This checks the ordered base digest before
/// validating the pair stream.
pub fn verify_ecc2k130(path: &Path) -> Result<PairCursor, String> {
    Ok(open_ecc2k130(path)?.cursor)
}

pub(crate) fn native_profile() -> Result<NativeProfile, String> {
    use super::ecc2k130_index_calculus::validated_profile;
    use crate::binary_ecc::curve::point_neg;
    use num_bigint::BigUint;
    use std::collections::BTreeMap;

    let (curve, target, base) = validated_profile()?;
    let basis = CheckpointBasis::new()?;
    let representatives = base
        .signed_orbits
        .iter()
        .map(|orbit| {
            orbit
                .first()
                .and_then(|&i| base.points.get(i))
                .cloned()
                .ok_or_else(|| "invalid signed factor-base orbit".to_string())
        })
        .collect::<Result<Vec<_>, _>>()?;
    let mut ordered = BTreeMap::new();
    for point in base.points {
        let key = basis.point_key(&point)?;
        let (x, y) = key
            .split_once(':')
            .ok_or("factor base includes the identity")?;
        let x = BigUint::parse_bytes(x.as_bytes(), 16).ok_or("invalid base x")?;
        let y = BigUint::parse_bytes(y.as_bytes(), 16).ok_or("invalid base y")?;
        if ordered.insert((x, y), (key, point)).is_some() {
            return Err("duplicate factor-base point".into());
        }
    }
    let points: Vec<(String, BinaryPoint)> = ordered.into_values().collect();
    let keys: Vec<&str> = points.iter().map(|(key, _)| key.as_str()).collect();
    let base_hash = hex::encode(Sha256::digest(
        serde_json::to_vec(&keys).map_err(|e| e.to_string())?,
    ));
    let index: std::collections::HashMap<&str, usize> = points
        .iter()
        .enumerate()
        .map(|(i, (key, _))| (key.as_str(), i))
        .collect();
    let inverse: Vec<usize> = points
        .iter()
        .map(|(_, point)| {
            let key = basis.point_key(&point_neg(point))?;
            index
                .get(key.as_str())
                .copied()
                .ok_or_else(|| "factor base is not closed under negation".to_string())
        })
        .collect::<Result<_, _>>()?;
    let profile: serde_json::Value =
        serde_json::from_str(include_str!("../../docs/ic/params/ecc2k130-fixed.json"))
            .map_err(|e| e.to_string())?;
    let mut identity = serde_json::Map::new();
    for name in [
        "schema_version",
        "curve",
        "generator",
        "factor_base",
        "summands",
    ] {
        identity.insert(
            name.into(),
            profile.get(name).ok_or("incomplete profile")?.clone(),
        );
    }
    let identity = hex::encode(Sha256::digest(
        serde_json::to_vec(&("fixed-koblitz-ic-v1", identity)).map_err(|e| e.to_string())?,
    ));
    let mut parameters = profile;
    parameters
        .as_object_mut()
        .ok_or("invalid profile")?
        .remove("targets");
    Ok(NativeProfile {
        curve,
        basis,
        target,
        identity,
        base_hash,
        points: points.into_iter().map(|(_, point)| point).collect(),
        inverse,
        representatives,
        parameters,
    })
}

pub(crate) fn open_ecc2k130(path: &Path) -> Result<VerifiedCampaign, String> {
    let profile = native_profile()?;
    let db = Connection::open_with_flags(path, OpenFlags::SQLITE_OPEN_READ_ONLY)
        .map_err(|e| format!("open campaign: {e}"))?;
    db.execute_batch("BEGIN").map_err(|e| e.to_string())?;
    let stored_base: String = db
        .query_row(
            "SELECT value FROM metadata WHERE name='base_order'",
            [],
            |row| row.get(0),
        )
        .map_err(|e| format!("campaign factor-base order: {e}"))?;
    let stored_base: String = serde_json::from_str(&stored_base).map_err(|e| e.to_string())?;
    if stored_base != profile.base_hash {
        return Err(
            "campaign factor-base ordering does not match the reconstructed profile".into(),
        );
    }
    let cursor = verify_snapshot(&db, &profile.identity, &profile.inverse)?;
    Ok(VerifiedCampaign {
        db,
        curve: profile.curve,
        basis: profile.basis,
        target: profile.target,
        identity: profile.identity,
        points: profile.points,
        inverse: profile.inverse,
        cursor,
    })
}

/// Open an existing database and validate its fixed-campaign identity and pair
/// checkpoint. The inverse index must come from a reconstructed factor base,
/// not from the checkpoint under validation.
pub fn verify_pairs(
    path: &Path,
    expected_identity: &str,
    inverse_index: &[usize],
) -> Result<PairCursor, String> {
    let db = Connection::open_with_flags(path, OpenFlags::SQLITE_OPEN_READ_ONLY)
        .map_err(|e| format!("open campaign: {e}"))?;
    db.execute_batch("BEGIN").map_err(|e| e.to_string())?;
    verify_snapshot(&db, expected_identity, inverse_index)
}

fn verify_snapshot(
    db: &Connection,
    expected_identity: &str,
    inverse_index: &[usize],
) -> Result<PairCursor, String> {
    let size = inverse_index.len();
    if size == 0
        || inverse_index
            .iter()
            .enumerate()
            .any(|(i, &j)| j >= size || inverse_index[j] != i)
    {
        return Err("invalid factor-base inverse index".into());
    }
    let identity: String = db
        .query_row(
            "SELECT value FROM metadata WHERE name='identity'",
            [],
            |row| row.get(0),
        )
        .map_err(|e| format!("campaign identity: {e}"))?;
    let identity: String = serde_json::from_str(&identity).map_err(|e| e.to_string())?;
    if identity != expected_identity {
        return Err("campaign identity does not match the requested profile".into());
    }
    let raw: Option<String> = db
        .query_row(
            "SELECT value FROM metadata WHERE name='pair_state'",
            [],
            |row| row.get(0),
        )
        .optional()
        .map_err(|e| e.to_string())?;
    let cursor: PairCursor = match raw {
        Some(raw) => serde_json::from_str(&raw).map_err(|e| format!("pair cursor: {e}"))?,
        None => PairCursor {
            i: 0,
            j: 0,
            serial: 0,
            hash: "0".repeat(64),
        },
    };
    if cursor.i > size
        || cursor.j < cursor.i
        || cursor.j > size
        || (cursor.i == size && cursor.j != size)
        || (cursor.i < size && cursor.j == size)
    {
        return Err("invalid pair-table cursor".into());
    }
    let mut stmt = db
        .prepare("SELECT serial,point,first,second FROM pairs ORDER BY serial")
        .map_err(|e| e.to_string())?;
    let mut rows = stmt.query([]).map_err(|e| e.to_string())?;
    let (mut i, mut j, mut serial) = (0usize, 0usize, 0u64);
    let mut hash = "0".repeat(64);
    while i < cursor.i || (i == cursor.i && j < cursor.j) {
        if inverse_index[i] != j {
            let row = rows
                .next()
                .map_err(|e| e.to_string())?
                .ok_or("pair checkpoint is missing a record")?;
            let record = PairRow {
                serial: row.get(0).map_err(|e| format!("pair serial: {e}"))?,
                point: row.get(1).map_err(|e| format!("pair point: {e}"))?,
                first: row.get(2).map_err(|e| format!("pair first index: {e}"))?,
                second: row.get(3).map_err(|e| format!("pair second index: {e}"))?,
            };
            if record.serial != serial || record.first != i || record.second != j {
                return Err("pair record order or indices do not match the cursor".into());
            }
            let encoded = serde_json::to_vec(&(&hash, serial, &record.point, i, j))
                .map_err(|e| e.to_string())?;
            hash = hex::encode(Sha256::digest(encoded));
            serial += 1;
        }
        j += 1;
        if j == size {
            i += 1;
            j = i;
        }
    }
    if rows.next().map_err(|e| e.to_string())?.is_some() {
        return Err("pair checkpoint has records beyond the cursor".into());
    }
    if cursor.serial != serial || cursor.hash != hash {
        return Err("pair checkpoint checksum does not match its records".into());
    }
    Ok(cursor)
}

#[cfg(test)]
mod tests {
    use super::*;
    use rusqlite::params;

    fn fixture() -> Connection {
        let db = Connection::open_in_memory().unwrap();
        db.execute_batch(
            "CREATE TABLE metadata (name TEXT PRIMARY KEY, value TEXT NOT NULL);
                          CREATE TABLE pairs (serial INTEGER PRIMARY KEY, point TEXT NOT NULL,
                                              first INTEGER NOT NULL, second INTEGER NOT NULL);",
        )
        .unwrap();
        db.execute(
            "INSERT INTO metadata VALUES ('identity', ?1)",
            [r#""test""#],
        )
        .unwrap();
        for (serial, (i, j, point)) in [(0, 0, "a:b"), (1, 1, "c:d")].into_iter().enumerate() {
            db.execute(
                "INSERT INTO pairs VALUES (?1,?2,?3,?4)",
                params![serial, point, i, j],
            )
            .unwrap();
        }
        // Produced independently by Python's canonical json.dumps and hashlib.
        let cursor = serde_json::json!({"i":2,"j":2,"serial":2,"hash":"e12d1905fdf56a1c9fc0cece0d21913c7cf7b3a79384972f13bf57c36372202b"}).to_string();
        db.execute("INSERT INTO metadata VALUES ('pair_state',?1)", [cursor])
            .unwrap();
        db
    }

    #[test]
    fn validates_complete_and_rejects_corruption() {
        let db = fixture();
        let inverse = [1, 0];
        let cursor = verify_snapshot(&db, "test", &inverse).unwrap();
        assert_eq!((cursor.i, cursor.j, cursor.serial), (2, 2, 2));
        assert!(verify_snapshot(&db, "different", &inverse).is_err());
        db.execute("UPDATE pairs SET point='altered' WHERE serial=1", [])
            .unwrap();
        assert!(verify_snapshot(&db, "test", &inverse).is_err());
    }

    #[test]
    fn validates_partial_and_empty_cursors() {
        let db = fixture();
        db.execute("DELETE FROM pairs WHERE serial=1", []).unwrap();
        db.execute("UPDATE metadata SET value=?1 WHERE name='pair_state'", [
            r#"{"i":1,"j":1,"serial":1,"hash":"24ef47828a4bea70d38cd3741dbc99f97babf2457ab836fa29825c87ee13c88a"}"#
        ]).unwrap();
        assert_eq!(verify_snapshot(&db, "test", &[1, 0]).unwrap().serial, 1);
        db.execute("DELETE FROM pairs", []).unwrap();
        db.execute("DELETE FROM metadata WHERE name='pair_state'", [])
            .unwrap();
        assert_eq!(verify_snapshot(&db, "test", &[1, 0]).unwrap().serial, 0);
    }

    #[test]
    fn rejects_missing_extra_and_misordered_rows_and_invalid_cursor() {
        let db = fixture();
        db.execute("DELETE FROM pairs WHERE serial=1", []).unwrap();
        assert!(verify_snapshot(&db, "test", &[1, 0]).is_err());
        let db = fixture();
        db.execute("INSERT INTO pairs VALUES (2,'e:f',1,1)", [])
            .unwrap();
        assert!(verify_snapshot(&db, "test", &[1, 0]).is_err());
        let db = fixture();
        db.execute("UPDATE pairs SET first=0, second=1 WHERE serial=1", [])
            .unwrap();
        assert!(verify_snapshot(&db, "test", &[1, 0]).is_err());
        assert!(verify_snapshot(&db, "test", &[0, 0]).is_err());
        db.execute(
            "UPDATE metadata SET value=?1 WHERE name='pair_state'",
            [r#"{"i":0,"j":2,"serial":2,"hash":"0"}"#],
        )
        .unwrap();
        assert!(verify_snapshot(&db, "test", &[1, 0]).is_err());
    }
}
