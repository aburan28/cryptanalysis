//! Initialization and ordered pair-table construction for the fixed profile.
//! The caller must hold the campaign's exclusive advisory writer lock.

use std::{path::Path, time::Instant};

use rayon::prelude::*;
use rusqlite::{params, Connection, OpenFlags, TransactionBehavior};
use sha2::{Digest, Sha256};

use super::ecc2k130_checkpoint::{native_profile, PairCursor, VerifiedCampaign};
use crate::binary_ecc::BinaryPoint;

/// Create an empty campaign transactionally. A nonempty database is never
/// modified here; a zero-schema file left by interrupted initialization can
/// safely be initialized again.
pub(crate) fn initialize(path: &Path) -> Result<(), String> {
    let mut db = Connection::open_with_flags(
        path,
        OpenFlags::SQLITE_OPEN_READ_WRITE | OpenFlags::SQLITE_OPEN_CREATE,
    )
    .map_err(|e| format!("open campaign for initialization: {e}"))?;
    let objects: u64 = db
        .query_row(
            "SELECT COUNT(*) FROM sqlite_master WHERE name NOT LIKE 'sqlite_%'",
            [],
            |r| r.get(0),
        )
        .map_err(|e| format!("inspect campaign schema: {e}"))?;
    if objects != 0 {
        return Ok(());
    }
    let profile = native_profile()?;
    let mut representatives = Vec::with_capacity(profile.representatives.len());
    for point in &profile.representatives {
        match point {
            BinaryPoint::Affine { x, y } => representatives.push(vec![
                format!("0x{:x}", profile.basis.to_coordinates(x)?),
                format!("0x{:x}", profile.basis.to_coordinates(y)?),
            ]),
            BinaryPoint::Infinity => {
                return Err("factor-base representative is the identity".into())
            }
        }
    }
    let checksum = hex::encode(Sha256::digest(
        serde_json::to_vec(&representatives).map_err(|e| e.to_string())?,
    ));
    let base = serde_json::json!({"points":representatives,"hash":checksum});
    db.execute_batch("PRAGMA synchronous=FULL")
        .map_err(|e| e.to_string())?;
    let transaction = db
        .transaction_with_behavior(TransactionBehavior::Immediate)
        .map_err(|e| format!("begin campaign initialization: {e}"))?;
    transaction.execute_batch("CREATE TABLE metadata (name TEXT PRIMARY KEY, value TEXT NOT NULL);
        CREATE TABLE pairs (serial INTEGER PRIMARY KEY, point TEXT NOT NULL, first INTEGER NOT NULL, second INTEGER NOT NULL);
        CREATE INDEX pair_lookup ON pairs(point);
        CREATE TABLE attempts (stream TEXT NOT NULL, number INTEGER NOT NULL, result TEXT NOT NULL, PRIMARY KEY(stream,number));
        CREATE TABLE relations (stream TEXT NOT NULL, number INTEGER NOT NULL, witness TEXT NOT NULL, coefficients TEXT NOT NULL, a TEXT NOT NULL, b TEXT NOT NULL, PRIMARY KEY(stream,number));
        CREATE TABLE targets (id TEXT PRIMARY KEY, point TEXT NOT NULL);
        CREATE TABLE solutions (id TEXT PRIMARY KEY, scalar TEXT NOT NULL);
        CREATE TABLE invocations (number INTEGER PRIMARY KEY, report TEXT NOT NULL);").map_err(|e| format!("create campaign schema: {e}"))?;
    for (name, value) in [
        ("identity", serde_json::json!(profile.identity)),
        ("parameters", profile.parameters),
        ("base", base),
        ("base_order", serde_json::json!(profile.base_hash)),
    ] {
        transaction
            .execute(
                "INSERT INTO metadata VALUES (?1,?2)",
                params![
                    name,
                    serde_json::to_string(&value).map_err(|e| e.to_string())?
                ],
            )
            .map_err(|e| format!("write campaign metadata: {e}"))?;
    }
    transaction
        .execute(
            "INSERT INTO targets VALUES ('ecc2k-130',?1)",
            [profile.basis.point_key(&profile.target)?],
        )
        .map_err(|e| format!("bind campaign target: {e}"))?;
    transaction
        .commit()
        .map_err(|e| format!("commit campaign initialization: {e}"))
}

/// Committed pair-table progress, measured in candidate pairs.
#[derive(Clone, Copy)]
pub struct PairProgress {
    pub considered: u64,
    pub total: u64,
    pub stored: u64,
    pub candidates_per_second: f64,
}

pub(crate) enum PairBuild {
    Complete,
    Stopped(PairProgress),
}

/// Build ordered candidate chunks and commit each chunk together with its
/// cursor and checksum. A false progress callback stops after the last commit.
pub(crate) fn build_pairs<F>(
    campaign: &mut VerifiedCampaign,
    workers: usize,
    budget: Option<u64>,
    mut progress: F,
) -> Result<PairBuild, String>
where
    F: FnMut(&PairProgress) -> bool,
{
    if !(1..=256).contains(&workers) {
        return Err("workers must be between 1 and 256".into());
    }
    let size = campaign.points.len();
    let total = (size as u64) * (size as u64 + 1) / 2;
    let considered = |state: &PairCursor| -> u64 {
        let i = state.i as u64;
        i * size as u64 - i * i.saturating_sub(1) / 2 + (state.j - state.i) as u64
    };
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(workers)
        .build()
        .map_err(|e| format!("create pair workers: {e}"))?;
    let mut done = 0u64;
    let started = Instant::now();
    let initial = PairProgress {
        considered: considered(&campaign.cursor),
        total,
        stored: campaign.cursor.serial,
        candidates_per_second: 0.0,
    };
    if campaign.cursor.i < size && !progress(&initial) {
        return Ok(PairBuild::Stopped(initial));
    }
    while campaign.cursor.i < size {
        if budget.is_some_and(|limit| done >= limit) {
            return Ok(PairBuild::Stopped(PairProgress {
                considered: considered(&campaign.cursor),
                total,
                stored: campaign.cursor.serial,
                candidates_per_second: done as f64 / started.elapsed().as_secs_f64().max(0.001),
            }));
        }
        let count = budget.map_or(256, |limit| (limit - done).min(256)) as usize;
        let mut candidates = Vec::with_capacity(count);
        let (mut i, mut j) = (campaign.cursor.i, campaign.cursor.j);
        while candidates.len() < count && i < size {
            candidates.push((i, j));
            j += 1;
            if j == size {
                i += 1;
                j = i;
            }
        }
        let points = &campaign.points;
        let inverse = &campaign.inverse;
        let curve = &campaign.curve;
        let basis = &campaign.basis;
        let results: Vec<Result<Option<String>, String>> = pool.install(|| {
            candidates
                .par_iter()
                .map(|&(i, j)| {
                    if inverse[i] == j {
                        return Ok(None);
                    }
                    let point = curve.add(&points[i], &points[j]);
                    if point == BinaryPoint::Infinity {
                        return Err("unexpected identity pair".into());
                    }
                    basis.point_key(&point).map(Some)
                })
                .collect()
        });
        let mut next = campaign.cursor.clone();
        let transaction = campaign
            .db
            .transaction_with_behavior(TransactionBehavior::Immediate)
            .map_err(|e| format!("begin pair chunk: {e}"))?;
        for ((first, second), result) in candidates.iter().copied().zip(results) {
            if let Some(key) = result? {
                let serial = next.serial;
                transaction
                    .execute(
                        "INSERT INTO pairs VALUES (?1,?2,?3,?4)",
                        params![serial, key, first, second],
                    )
                    .map_err(|e| format!("save pair: {e}"))?;
                next.hash = hex::encode(Sha256::digest(
                    serde_json::to_vec(&(&next.hash, serial, &key, first, second))
                        .map_err(|e| e.to_string())?,
                ));
                next.serial += 1;
            }
            next.j += 1;
            if next.j == size {
                next.i += 1;
                next.j = next.i;
            }
        }
        transaction
            .execute(
                "INSERT OR REPLACE INTO metadata VALUES ('pair_state',?1)",
                [serde_json::to_string(&next).map_err(|e| e.to_string())?],
            )
            .map_err(|e| format!("save pair cursor: {e}"))?;
        transaction
            .commit()
            .map_err(|e| format!("commit pair chunk: {e}"))?;
        campaign.cursor = next;
        done += candidates.len() as u64;
        let seconds = started.elapsed().as_secs_f64().max(0.001);
        let report = PairProgress {
            considered: considered(&campaign.cursor),
            total,
            stored: campaign.cursor.serial,
            candidates_per_second: done as f64 / seconds,
        };
        if !progress(&report) {
            return Ok(PairBuild::Stopped(report));
        }
    }
    Ok(PairBuild::Complete)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::binary_ecc::curve::point_neg;
    use crate::cryptanalysis::ecc2k130_checkpoint::{open_ecc2k130, verify_pairs};
    use crate::cryptanalysis::ecc2k130_index_calculus::{self, CheckpointBasis};
    use num_bigint::BigUint;

    fn path(label: &str) -> std::path::PathBuf {
        std::env::temp_dir().join(format!(
            "crax-{label}-{}-{}.sqlite3",
            std::process::id(),
            std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .unwrap()
                .as_nanos()
        ))
    }

    fn toy(path: &Path) -> VerifiedCampaign {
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
        let db = Connection::open(path).unwrap();
        db.execute_batch("CREATE TABLE metadata (name TEXT PRIMARY KEY, value TEXT NOT NULL); CREATE TABLE pairs (serial INTEGER PRIMARY KEY, point TEXT NOT NULL, first INTEGER NOT NULL, second INTEGER NOT NULL)").unwrap();
        db.execute("INSERT INTO metadata VALUES ('identity','\"test\"')", [])
            .unwrap();
        VerifiedCampaign {
            db,
            curve,
            basis,
            target: g,
            identity: "test".into(),
            points,
            inverse: vec![3, 4, 5, 0, 1, 2],
            cursor: PairCursor {
                i: 0,
                j: 0,
                serial: 0,
                hash: "0".repeat(64),
            },
        }
    }

    #[test]
    fn partial_chunks_resume_and_match_python_hash_with_multiple_workers() {
        let a = path("pairs-a");
        let b = path("pairs-b");
        let mut first = toy(&a);
        let mut single = toy(&b);
        assert!(matches!(
            build_pairs(&mut first, 4, Some(5), |_| true).unwrap(),
            PairBuild::Stopped(_)
        ));
        assert_eq!(
            (first.cursor.i, first.cursor.j, first.cursor.serial),
            (0, 5, 4)
        );
        assert_eq!(
            first.cursor.hash,
            "090a90a445bb3c941fca4fa9162890ba2329be7dfc0f52cb3026f6f46ee67479"
        );
        assert_eq!(
            verify_pairs(&a, "test", &first.inverse).unwrap(),
            first.cursor
        );
        assert!(matches!(
            build_pairs(&mut first, 4, None, |_| true).unwrap(),
            PairBuild::Complete
        ));
        assert!(matches!(
            build_pairs(&mut single, 1, None, |_| true).unwrap(),
            PairBuild::Complete
        ));
        assert_eq!(first.cursor, single.cursor);
        assert_eq!(
            verify_pairs(&a, "test", &first.inverse).unwrap(),
            first.cursor
        );
        drop(first);
        drop(single);
        std::fs::remove_file(a).unwrap();
        std::fs::remove_file(b).unwrap();
    }

    #[test]
    fn initializes_an_empty_fixed_campaign_without_overwriting_existing_schema() {
        let p = path("initialize");
        initialize(&p).unwrap();
        let campaign = open_ecc2k130(&p).unwrap();
        assert_eq!(
            (campaign.cursor.i, campaign.cursor.j, campaign.cursor.serial),
            (0, 0, 0)
        );
        drop(campaign);
        initialize(&p).unwrap();
        assert!(open_ecc2k130(&p).is_ok());
        std::fs::remove_file(p).unwrap();
    }
}
