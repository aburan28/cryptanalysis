//! Durable fixed-campaign collection primitives for ECC2K-130.
//!
//! A single writer holds the same advisory lock as the existing campaign.
//! A probe is committed together with any checked relation in one transaction.

use std::{
    fs::{File, OpenOptions},
    path::Path,
    time::Duration,
};

use fs2::FileExt;
use num_bigint::BigUint;
use rusqlite::{params, Connection, OpenFlags, OptionalExtension, TransactionBehavior};

use super::ecc2k130_checkpoint::open_ecc2k130;
use super::ecc2k130_matrix::RelationMatrix;
use super::ecc2k130_pairs::{self, PairBuild, PairProgress};
use super::ecc2k130_search::{PairDecomposer, ProbeStream};
use crate::binary_ecc::BinaryPoint;

/// A single durable attempt and whether it produced a verified relation.
pub struct AttemptReport {
    pub number: u64,
    pub relation: bool,
    pub rank: usize,
    pub solution: Option<BigUint>,
}

/// A run ends only after a verified scalar or an explicit interruption.
pub enum RunOutcome {
    Solved(BigUint),
    Interrupted,
}

/// Pair preparation either completes or stops after a committed chunk.
pub enum PrepareOutcome {
    Ready(NativeCampaign),
    Stopped(PairProgress),
}

/// A writer for an existing, completely built fixed campaign.
pub struct NativeCampaign {
    decomposer: PairDecomposer,
    next: [u64; 2],
    matrix: RelationMatrix,
    solution: Option<BigUint>,
    // Fields drop in declaration order: release the lock after SQLite closes.
    _lock: File,
}

impl NativeCampaign {
    /// Acquire the campaign lock and check all reusable evidence before any
    /// attempt is written. This currently requires an existing pair table.
    pub fn open(dir: &Path) -> Result<Self, String> {
        let path = dir.join("campaign.sqlite3");
        if !path.is_file() {
            return Err(format!("campaign database not found: {}", path.display()));
        }
        match Self::prepare(dir, 1, Some(0), |_| true)? {
            PrepareOutcome::Ready(campaign) => Ok(campaign),
            PrepareOutcome::Stopped(_) => {
                Err("pair table is incomplete; complete pair generation before searching".into())
            }
        }
    }

    /// Initialize or resume ordered pair construction. The callback sees only
    /// committed progress and may request a clean interruption by returning false.
    pub fn prepare<F>(
        dir: &Path,
        workers: usize,
        budget: Option<u64>,
        progress: F,
    ) -> Result<PrepareOutcome, String>
    where
        F: FnMut(&PairProgress) -> bool,
    {
        if !(1..=256).contains(&workers) {
            return Err("workers must be between 1 and 256".into());
        }
        std::fs::create_dir_all(dir).map_err(|e| format!("create campaign directory: {e}"))?;
        let path = dir.join("campaign.sqlite3");
        let lock = OpenOptions::new()
            .create(true)
            .append(true)
            .open(dir.join("campaign.lock"))
            .map_err(|e| format!("open campaign lock: {e}"))?;
        lock.try_lock_exclusive()
            .map_err(|e| format!("campaign is in use or cannot be locked: {e}"))?;
        ecc2k130_pairs::initialize(&path)?;
        let mut checked = open_ecc2k130(&path)?;
        // The advisory writer lock prevents another compatible engine from
        // changing the checked table while this snapshot is replaced.
        checked
            .db
            .execute_batch("COMMIT")
            .map_err(|e| format!("close read snapshot: {e}"))?;
        let db = Connection::open_with_flags(&path, OpenFlags::SQLITE_OPEN_READ_WRITE)
            .map_err(|e| format!("open campaign for writing: {e}"))?;
        db.busy_timeout(Duration::from_secs(5))
            .map_err(|e| e.to_string())?;
        db.execute_batch("PRAGMA synchronous=FULL")
            .map_err(|e| e.to_string())?;
        checked.db = db;
        match ecc2k130_pairs::build_pairs(&mut checked, workers, budget, progress)? {
            PairBuild::Stopped(state) => return Ok(PrepareOutcome::Stopped(state)),
            PairBuild::Complete => {}
        }
        let decomposer = PairDecomposer::from_verified(checked)?;
        let mut campaign = Self {
            matrix: RelationMatrix::new(14, decomposer.campaign.curve.subgroup_order.clone())?,
            decomposer,
            next: [0, 0],
            solution: None,
            _lock: lock,
        };
        campaign.next = [
            validate_cursor(
                &campaign.decomposer.campaign.db,
                ProbeStream::Precompute.name(),
            )?,
            validate_cursor(&campaign.decomposer.campaign.db, ProbeStream::Target.name())?,
        ];
        let (matrix, solution) = campaign.replay()?;
        campaign.matrix = matrix;
        campaign.solution = solution;
        if let Some(value) = campaign.matrix.target() {
            campaign.verify_solution(&value)?;
            if campaign.solution.is_none() {
                campaign
                    .decomposer
                    .campaign
                    .db
                    .execute(
                        "INSERT INTO solutions VALUES ('ecc2k-130',?1)",
                        [value.to_string()],
                    )
                    .map_err(|e| format!("save recovered solution: {e}"))?;
                campaign.solution = Some(value);
            }
        }
        Ok(PrepareOutcome::Ready(campaign))
    }

    fn replay(&self) -> Result<(RelationMatrix, Option<BigUint>), String> {
        let mut matrix =
            RelationMatrix::new(14, self.decomposer.campaign.curve.subgroup_order.clone())?;
        for stream in [ProbeStream::Precompute, ProbeStream::Target] {
            let mut statement = self.decomposer.campaign.db.prepare(
                "SELECT r.number,r.witness,r.coefficients,r.a,r.b,a.number FROM relations r LEFT JOIN attempts a ON a.stream=r.stream AND a.number=r.number WHERE r.stream=?1 ORDER BY r.number"
            ).map_err(|e| format!("read saved relations: {e}"))?;
            let mut rows = statement
                .query([stream.name()])
                .map_err(|e| e.to_string())?;
            while let Some(row) = rows.next().map_err(|e| e.to_string())? {
                let number: u64 = row.get(0).map_err(|e| e.to_string())?;
                let witness: String = row.get(1).map_err(|e| e.to_string())?;
                let coefficients: String = row.get(2).map_err(|e| e.to_string())?;
                let a: String = row.get(3).map_err(|e| e.to_string())?;
                let b: String = row.get(4).map_err(|e| e.to_string())?;
                let attempt: Option<u64> = row.get(5).map_err(|e| e.to_string())?;
                if attempt != Some(number) {
                    return Err("saved relation has no matching attempt".into());
                }
                let witness: [usize; 3] =
                    serde_json::from_str(&witness).map_err(|e| format!("saved witness: {e}"))?;
                let probe = self.decomposer.probe(stream, number)?;
                if a != probe.a.to_string() || b != probe.b.to_string() {
                    return Err("saved relation probe coefficients do not match".into());
                }
                let expected = self.decomposer.relation(witness, &probe.point)?;
                if parse_coefficients(&coefficients)? != expected {
                    return Err("saved relation coefficients do not match its witness".into());
                }
                matrix.push(&expected, &probe.a, &probe.b)?;
            }
        }
        let saved: Option<String> = self
            .decomposer
            .campaign
            .db
            .query_row(
                "SELECT scalar FROM solutions WHERE id='ecc2k-130'",
                [],
                |row| row.get(0),
            )
            .optional()
            .map_err(|e| format!("read saved solution: {e}"))?;
        let solution = saved
            .map(|value| BigUint::parse_bytes(value.as_bytes(), 10).ok_or("invalid saved scalar"))
            .transpose()?;
        if let Some(scalar) = &solution {
            self.verify_solution(scalar)?;
        }
        Ok((matrix, solution))
    }

    fn verify_solution(&self, scalar: &BigUint) -> Result<(), String> {
        if scalar >= &self.decomposer.campaign.curve.subgroup_order
            || self
                .decomposer
                .campaign
                .curve
                .mul(self.decomposer.campaign.curve.generator(), scalar)
                != self.decomposer.campaign.target
        {
            return Err("candidate solution failed verification".into());
        }
        Ok(())
    }

    /// The recovered scalar, if its point multiplication was checked.
    pub fn solution(&self) -> Option<&BigUint> {
        self.solution.as_ref()
    }

    /// Current durable attempt and relation counts and the replayed rank.
    pub fn counts(&self) -> Result<(u64, u64, usize), String> {
        let attempts = self.next[0]
            .checked_add(self.next[1])
            .ok_or("attempt count overflow")?;
        let relations: u64 = self
            .decomposer
            .campaign
            .db
            .query_row("SELECT COUNT(*) FROM relations", [], |row| row.get(0))
            .map_err(|e| format!("count relations: {e}"))?;
        Ok((attempts, relations, self.matrix.rank()))
    }

    /// Collect continuously, alternating the existing target and precompute
    /// streams. Returning false from `progress` explicitly interrupts the run;
    /// each completed probe has already been durably committed at that point.
    pub fn run<F>(&mut self, mut progress: F) -> Result<RunOutcome, String>
    where
        F: FnMut(ProbeStream, &AttemptReport) -> bool,
    {
        self.run_with_workers(1, &mut progress)
    }

    /// Run continuously using the requested number of CPU search workers.
    pub fn run_with_workers<F>(
        &mut self,
        workers: usize,
        mut progress: F,
    ) -> Result<RunOutcome, String>
    where
        F: FnMut(ProbeStream, &AttemptReport) -> bool,
    {
        if !(1..=256).contains(&workers) {
            return Err("workers must be between 1 and 256".into());
        }
        if let Some(value) = &self.solution {
            return Ok(RunOutcome::Solved(value.clone()));
        }
        loop {
            for stream in [ProbeStream::Target, ProbeStream::Precompute] {
                let report = self.collect_one_with_workers(stream, workers)?;
                let keep_running = progress(stream, &report);
                if let Some(value) = report.solution {
                    return Ok(RunOutcome::Solved(value));
                }
                if !keep_running {
                    return Ok(RunOutcome::Interrupted);
                }
            }
        }
    }

    /// Perform one complete probe and durably commit its result. Repeating this
    /// method resumes at the next unused counter; it imposes no attempt limit.
    pub fn collect_one(&mut self, stream: ProbeStream) -> Result<AttemptReport, String> {
        self.collect_one_with_workers(stream, 1)
    }

    /// Perform and commit one probe, partitioning its search over CPU workers.
    pub fn collect_one_with_workers(
        &mut self,
        stream: ProbeStream,
        workers: usize,
    ) -> Result<AttemptReport, String> {
        if self.solution.is_some() {
            return Err("campaign already has a verified solution".into());
        }
        let index = match stream {
            ProbeStream::Precompute => 0,
            ProbeStream::Target => 1,
        };
        let number = self.next[index];
        if number > i64::MAX as u64 {
            return Err("attempt counter exhausted".into());
        }
        let probe = self.decomposer.probe(stream, number)?;
        let witness = self.decomposer.decompose_parallel(&probe.point, workers)?;
        let coefficients = witness
            .map(|w| self.decomposer.relation(w, &probe.point))
            .transpose()?;
        let mut matrix = self.matrix.clone();
        if let Some(row) = &coefficients {
            matrix.push(row, &probe.a, &probe.b)?;
        }
        let solution = matrix.target();
        if let Some(value) = &solution {
            self.verify_solution(value)?;
        }
        commit_attempt(
            &mut self.decomposer.campaign.db,
            stream.name(),
            number,
            witness,
            coefficients.as_deref(),
            probe.point == BinaryPoint::Infinity,
            &probe.a,
            &probe.b,
            solution.as_ref(),
        )?;
        self.next[index] = number.checked_add(1).ok_or("attempt counter exhausted")?;
        self.matrix = matrix;
        self.solution = solution.clone();
        Ok(AttemptReport {
            number,
            relation: witness.is_some(),
            rank: self.matrix.rank(),
            solution,
        })
    }
}

fn validate_cursor(db: &Connection, stream: &str) -> Result<u64, String> {
    let (count, minimum, maximum): (u64, Option<i64>, Option<i64>) = db
        .query_row(
            "SELECT COUNT(*), MIN(number), MAX(number) FROM attempts WHERE stream=?1",
            [stream],
            |row| Ok((row.get(0)?, row.get(1)?, row.get(2)?)),
        )
        .map_err(|e| format!("read attempt cursor: {e}"))?;
    let next = match maximum {
        None if count == 0 => 0,
        Some(n) if n >= 0 && minimum == Some(0) => n as u64 + 1,
        _ => return Err("attempt counters are incomplete".into()),
    };
    if count != next {
        return Err("attempt counters are incomplete".into());
    }
    Ok(next)
}

fn current_next(db: &Connection, stream: &str) -> Result<u64, String> {
    let maximum: Option<i64> = db
        .query_row(
            "SELECT MAX(number) FROM attempts WHERE stream=?1",
            [stream],
            |row| row.get(0),
        )
        .map_err(|e| format!("read attempt cursor: {e}"))?;
    match maximum {
        None => Ok(0),
        Some(n) if n >= 0 => Ok(n as u64 + 1),
        _ => Err("invalid attempt cursor".into()),
    }
}

fn parse_coefficients(encoded: &str) -> Result<Vec<BigUint>, String> {
    let inner = encoded
        .trim()
        .strip_prefix('[')
        .and_then(|s| s.strip_suffix(']'))
        .ok_or("invalid relation coefficient array")?;
    if inner.trim().is_empty() {
        return Ok(Vec::new());
    }
    inner
        .split(',')
        .map(|s| {
            let s = s.trim();
            if s.is_empty()
                || !s.bytes().all(|b| b.is_ascii_digit())
                || (s.len() > 1 && s.starts_with('0'))
            {
                return Err("invalid relation coefficient".into());
            }
            BigUint::parse_bytes(s.as_bytes(), 10)
                .ok_or_else(|| "invalid relation coefficient".into())
        })
        .collect()
}

fn commit_attempt(
    db: &mut Connection,
    stream: &str,
    number: u64,
    witness: Option<[usize; 3]>,
    coefficients: Option<&[BigUint]>,
    identity_excluded: bool,
    a: &BigUint,
    b: &BigUint,
    solution: Option<&BigUint>,
) -> Result<(), String> {
    if witness.is_some() != coefficients.is_some() || (identity_excluded && witness.is_some()) {
        return Err("relation witness and coefficients must be saved together".into());
    }
    let transaction = db
        .transaction_with_behavior(TransactionBehavior::Immediate)
        .map_err(|e| format!("begin attempt: {e}"))?;
    if current_next(&transaction, stream)? != number {
        return Err("attempt cursor changed before commit".into());
    }
    if let (Some(witness), Some(coefficients)) = (witness, coefficients) {
        let row = format!(
            "[{}]",
            coefficients
                .iter()
                .map(ToString::to_string)
                .collect::<Vec<_>>()
                .join(",")
        );
        let witness = serde_json::to_string(&witness).map_err(|e| e.to_string())?;
        transaction
            .execute(
                "INSERT INTO relations VALUES (?1,?2,?3,?4,?5,?6)",
                params![stream, number, witness, row, a.to_string(), b.to_string()],
            )
            .map_err(|e| format!("save relation: {e}"))?;
    }
    let result = if witness.is_some() {
        r#"{"solver":"pairs","status":"verified"}"#
    } else if identity_excluded {
        r#"{"solver":"pairs","status":"identity_excluded"}"#
    } else {
        r#"{"solver":"pairs","status":"unsat"}"#
    };
    transaction
        .execute(
            "INSERT INTO attempts VALUES (?1,?2,?3)",
            params![stream, number, result],
        )
        .map_err(|e| format!("save attempt: {e}"))?;
    if let Some(value) = solution {
        transaction
            .execute(
                "INSERT INTO solutions VALUES ('ecc2k-130',?1)",
                [value.to_string()],
            )
            .map_err(|e| format!("save solution: {e}"))?;
    }
    transaction
        .commit()
        .map_err(|e| format!("commit attempt: {e}"))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn database() -> Connection {
        let db = Connection::open_in_memory().unwrap();
        db.execute_batch("CREATE TABLE attempts (stream TEXT NOT NULL, number INTEGER NOT NULL, result TEXT NOT NULL, PRIMARY KEY(stream,number)); CREATE TABLE relations (stream TEXT NOT NULL, number INTEGER NOT NULL, witness TEXT NOT NULL, coefficients TEXT NOT NULL, a TEXT NOT NULL, b TEXT NOT NULL, PRIMARY KEY(stream,number)); CREATE TABLE solutions (id TEXT PRIMARY KEY, scalar TEXT NOT NULL);").unwrap();
        db
    }

    #[test]
    fn commits_relation_and_attempt_atomically_and_resumes() {
        let mut db = database();
        let a = BigUint::from(4u8);
        let b = BigUint::from(7u8);
        let huge = BigUint::parse_bytes(b"680564733841876926932320129493409985128", 10).unwrap();
        commit_attempt(&mut db, "precompute", 0, None, None, false, &a, &b, None).unwrap();
        assert_eq!(validate_cursor(&db, "precompute").unwrap(), 1);
        commit_attempt(
            &mut db,
            "precompute",
            1,
            Some([0, 2, 4]),
            Some(&[huge.clone(), a.clone()]),
            false,
            &a,
            &b,
            None,
        )
        .unwrap();
        assert_eq!(validate_cursor(&db, "precompute").unwrap(), 2);
        let saved: String = db
            .query_row(
                "SELECT coefficients FROM relations WHERE stream='precompute' AND number=1",
                [],
                |row| row.get(0),
            )
            .unwrap();
        assert_eq!(parse_coefficients(&saved).unwrap(), vec![huge, a.clone()]);
        assert!(commit_attempt(&mut db, "precompute", 1, None, None, false, &a, &b, None).is_err());
        db.execute(
            "INSERT INTO relations VALUES ('precompute',2,'[]','[]','1','0')",
            [],
        )
        .unwrap();
        assert!(commit_attempt(
            &mut db,
            "precompute",
            2,
            Some([0, 1, 2]),
            Some(&[a.clone()]),
            false,
            &a,
            &b,
            None
        )
        .is_err());
        assert_eq!(validate_cursor(&db, "precompute").unwrap(), 2);
        assert!(commit_attempt(
            &mut db,
            "precompute",
            2,
            Some([0, 1, 2]),
            None,
            false,
            &a,
            &b,
            None
        )
        .is_err());
        db.execute("INSERT INTO attempts VALUES ('precompute',3,'{}')", [])
            .unwrap();
        assert!(validate_cursor(&db, "precompute").is_err());
    }

    #[test]
    fn a_solution_conflict_rolls_back_its_attempt_and_relation() {
        let mut db = database();
        db.execute("INSERT INTO solutions VALUES ('ecc2k-130','9')", [])
            .unwrap();
        let a = BigUint::from(1u8);
        assert!(commit_attempt(
            &mut db,
            "target:ecc2k-130",
            0,
            Some([0, 1, 2]),
            Some(&[a.clone()]),
            false,
            &a,
            &a,
            Some(&a)
        )
        .is_err());
        assert_eq!(validate_cursor(&db, "target:ecc2k-130").unwrap(), 0);
        let count: u64 = db
            .query_row("SELECT COUNT(*) FROM relations", [], |row| row.get(0))
            .unwrap();
        assert_eq!(count, 0);
    }

    #[test]
    fn coefficient_parser_rejects_noncanonical_numbers() {
        for bad in ["[01]", "[-1]", "[+1]", "[1e2]", "[1,]", "garbage"] {
            assert!(parse_coefficients(bad).is_err(), "{bad}");
        }
        assert_eq!(
            parse_coefficients("[ 0, 12 ]").unwrap(),
            vec![BigUint::from(0u8), BigUint::from(12u8)]
        );
    }
}
