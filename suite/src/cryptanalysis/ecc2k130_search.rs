//! Exact three-point lookup against an existing fixed ECC2K-130 pair table.
//!
//! The database is opened read-only and checked before use. A long-lived
//! SQLite read transaction may delay a concurrent writer using rollback-journal
//! mode; callers should use the campaign's single-writer coordination.

use std::{collections::HashMap, path::Path};

use num_bigint::BigUint;
use num_traits::{One, Zero};
use rusqlite::Connection;
use sha2::{Digest, Sha256};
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
    pub(crate) campaign: VerifiedCampaign,
    transport: OrbitTransport,
}

struct OrbitTransport {
    representatives: Vec<BinaryPoint>,
    columns: Vec<(usize, BigUint)>,
}

/// The two durable probe streams used by the fixed challenge campaign.
#[derive(Clone, Copy, Debug)]
pub enum ProbeStream {
    Precompute,
    Target,
}

impl ProbeStream {
    pub(crate) fn name(self) -> &'static str {
        match self {
            Self::Precompute => "precompute",
            Self::Target => "target:ecc2k-130",
        }
    }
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
        Self::from_verified(campaign)
    }

    pub(crate) fn from_verified(campaign: VerifiedCampaign) -> Result<Self, String> {
        if campaign.cursor.i != campaign.points.len() {
            return Err(
                "pair table is incomplete; complete pair generation before searching".into(),
            );
        }
        let transport = load_transport(&campaign)?;
        Ok(Self {
            campaign,
            transport,
        })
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

    /// Partition a complete lookup across CPU workers. Each worker opens its
    /// own read-only snapshot and checks the campaign identity and pair cursor.
    pub fn decompose_parallel(
        &self,
        target: &BinaryPoint,
        workers: usize,
    ) -> Result<Option<[usize; 3]>, String> {
        if !(1..=256).contains(&workers) {
            return Err("workers must be between 1 and 256".into());
        }
        if workers == 1 {
            return self.decompose(target);
        }
        if !validate_query(
            &self.campaign.curve,
            &self.campaign.points,
            &self.campaign.inverse,
            target,
        )? {
            return Ok(None);
        }
        let path = self
            .campaign
            .db
            .path()
            .ok_or("parallel lookup needs a file-backed campaign")?
            .to_owned();
        let size = self.campaign.points.len();
        let chunk = size.div_ceil(workers.min(size));
        let curve = &self.campaign.curve;
        let basis = &self.campaign.basis;
        let points = &self.campaign.points;
        let inverse = &self.campaign.inverse;
        let expected_identity = &self.campaign.identity;
        let expected_cursor = &self.campaign.cursor;
        std::thread::scope(|scope| {
            let mut handles = Vec::new();
            for start in (0..size).step_by(chunk) {
                let end = (start + chunk).min(size);
                let path = &path;
                handles.push(scope.spawn(move || {
                    let db = Connection::open_with_flags(
                        path,
                        rusqlite::OpenFlags::SQLITE_OPEN_READ_ONLY,
                    )
                    .map_err(|e| format!("open worker database: {e}"))?;
                    db.execute_batch("BEGIN")
                        .map_err(|e| format!("open worker snapshot: {e}"))?;
                    let identity: String = db
                        .query_row(
                            "SELECT value FROM metadata WHERE name='identity'",
                            [],
                            |r| r.get(0),
                        )
                        .map_err(|e| e.to_string())?;
                    let identity: String =
                        serde_json::from_str(&identity).map_err(|e| e.to_string())?;
                    let cursor: String = db
                        .query_row(
                            "SELECT value FROM metadata WHERE name='pair_state'",
                            [],
                            |r| r.get(0),
                        )
                        .map_err(|e| e.to_string())?;
                    let cursor: crate::cryptanalysis::ecc2k130_checkpoint::PairCursor =
                        serde_json::from_str(&cursor).map_err(|e| e.to_string())?;
                    if &identity != expected_identity || &cursor != expected_cursor {
                        return Err("campaign pair table changed while starting workers".into());
                    }
                    search_range(&db, curve, basis, points, inverse, target, start..end)
                }));
            }
            let mut found = None;
            for handle in handles {
                let result = handle.join().map_err(|_| "pair lookup worker panicked")??;
                if found.is_none() {
                    found = result;
                }
            }
            Ok(found)
        })
    }

    /// Convert a proper witness into coefficients for the persisted orbit
    /// representatives, independently checking both point reconstructions.
    pub fn relation(
        &self,
        witness: [usize; 3],
        target: &BinaryPoint,
    ) -> Result<Vec<BigUint>, String> {
        relation_coefficients(
            &self.campaign.curve,
            &self.campaign.points,
            &self.campaign.inverse,
            &self.transport,
            witness,
            target,
        )
    }
}

fn load_transport(campaign: &VerifiedCampaign) -> Result<OrbitTransport, String> {
    let raw: String = campaign
        .db
        .query_row("SELECT value FROM metadata WHERE name='base'", [], |row| {
            row.get(0)
        })
        .map_err(|e| format!("factor-base representatives: {e}"))?;
    let document: serde_json::Value =
        serde_json::from_str(&raw).map_err(|e| format!("factor-base metadata: {e}"))?;
    let encoded = document
        .get("points")
        .and_then(|v| v.as_array())
        .ok_or("invalid factor-base representatives")?;
    let checksum = hex::encode(Sha256::digest(
        serde_json::to_vec(encoded).map_err(|e| e.to_string())?,
    ));
    if document.get("hash").and_then(|v| v.as_str()) != Some(checksum.as_str()) {
        return Err("factor-base representative checksum mismatch".into());
    }
    let curve = &campaign.curve;
    let basis = &campaign.basis;
    let order = &curve.subgroup_order;
    let mut representatives = Vec::new();
    let mut lookup: HashMap<String, (usize, BigUint)> = HashMap::new();
    for item in encoded {
        let coords = item
            .as_array()
            .filter(|a| a.len() == 2)
            .ok_or("invalid factor-base representative")?;
        let parse = |v: &serde_json::Value| -> Result<BigUint, String> {
            let value = v
                .as_str()
                .and_then(|s| s.strip_prefix("0x"))
                .ok_or("invalid representative coordinate")?;
            BigUint::parse_bytes(value.as_bytes(), 16)
                .ok_or_else(|| "invalid representative coordinate".into())
        };
        let x = parse(&coords[0])?;
        let y = parse(&coords[1])?;
        if x.iter_u64_digits().map(u64::count_ones).sum::<u32>() > 2 || x.is_zero() {
            return Err("representative violates the factor-base recipe".into());
        }
        let representative = BinaryPoint::Affine {
            x: basis.from_coordinates(&x)?,
            y: basis.from_coordinates(&y)?,
        };
        if !curve.curve.is_on_curve(&representative)
            || curve.mul(&representative, order) != BinaryPoint::Infinity
        {
            return Err("factor-base representative is not in the subgroup".into());
        }
        let column = representatives.len();
        let mut point = representative.clone();
        let mut coeff = BigUint::one();
        for _ in 0..curve.n {
            for (signed, value) in [
                (&point, coeff.clone()),
                (&point_neg(&point), order - &coeff),
            ] {
                let key = basis.point_key(signed)?;
                if let Some(previous) = lookup.insert(key, (column, value.clone())) {
                    if previous != (column, value) {
                        return Err("factor-base orbit transport is inconsistent".into());
                    }
                }
            }
            point = curve.frobenius(&point);
            coeff = coeff * &curve.lambda % order;
        }
        representatives.push(representative);
    }
    if representatives.len() != 14 || lookup.len() != campaign.points.len() {
        return Err("factor-base orbit coverage is incomplete".into());
    }
    let columns = campaign
        .points
        .iter()
        .map(|point| {
            let key = basis.point_key(point)?;
            lookup
                .get(&key)
                .cloned()
                .ok_or_else(|| "factor-base orbit point is missing".to_string())
        })
        .collect::<Result<_, _>>()?;
    Ok(OrbitTransport {
        representatives,
        columns,
    })
}

fn relation_coefficients(
    curve: &KoblitzCurve,
    points: &[BinaryPoint],
    inverse: &[usize],
    transport: &OrbitTransport,
    witness: [usize; 3],
    target: &BinaryPoint,
) -> Result<Vec<BigUint>, String> {
    if witness.iter().any(|&i| i >= points.len()) {
        return Err("relation witness has an invalid index".into());
    }
    if inverse[witness[0]] == witness[1]
        || inverse[witness[0]] == witness[2]
        || inverse[witness[1]] == witness[2]
    {
        return Err("relation witness contains inverse points".into());
    }
    let sum = curve.add(
        &points[witness[0]],
        &curve.add(&points[witness[1]], &points[witness[2]]),
    );
    if sum != *target {
        return Err("relation witness does not reconstruct the query".into());
    }
    let mut row = vec![BigUint::zero(); transport.representatives.len()];
    for index in witness {
        let (column, coefficient) = &transport.columns[index];
        row[*column] = (&row[*column] + coefficient) % &curve.subgroup_order;
    }
    let mut reconstructed = BinaryPoint::Infinity;
    for (representative, coefficient) in transport.representatives.iter().zip(&row) {
        if !coefficient.is_zero() {
            reconstructed = curve.add(&reconstructed, &curve.mul(representative, coefficient));
        }
    }
    if reconstructed != *target {
        return Err("relation coefficients failed orbit reconstruction".into());
    }
    Ok(row)
}

fn make_probe(
    curve: &KoblitzCurve,
    target: &BinaryPoint,
    identity: &str,
    stream: ProbeStream,
    number: u64,
) -> Result<Probe, String> {
    let name = stream.name();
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
    if !validate_query(curve, points, inverse, target)? {
        return Ok(None);
    }
    search_range(db, curve, basis, points, inverse, target, 0..points.len())
}

fn validate_query(
    curve: &KoblitzCurve,
    points: &[BinaryPoint],
    inverse: &[usize],
    target: &BinaryPoint,
) -> Result<bool, String> {
    if *target == BinaryPoint::Infinity {
        return Ok(false);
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
    if points.is_empty() {
        return Err("empty factor base".into());
    }
    Ok(true)
}

fn search_range(
    db: &Connection,
    curve: &KoblitzCurve,
    basis: &CheckpointBasis,
    points: &[BinaryPoint],
    inverse: &[usize],
    target: &BinaryPoint,
    range: std::ops::Range<usize>,
) -> Result<Option<[usize; 3]>, String> {
    let mut query = db
        .prepare("SELECT first,second FROM pairs WHERE point=?1 ORDER BY serial")
        .map_err(|e| format!("prepare pair lookup: {e}"))?;
    for first in range {
        let point = &points[first];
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
    fn transport_matches_python_fixed_campaign_relation() {
        // Public, deterministic factor-base metadata generated by the Python
        // engine. The expected row below is calculated independently by it.
        let saved = r#"{"hash":"46309bf4b37cc8fcd6e4c7eff8b2ff4ba8800d556aaab1f98225c8ee565a0a0b","points":[["0x3","0x7e32fee95522eb4b7e187f8d6d2f1a3b2"],["0xc","0x61dacf8bb088c490af6c3d87d86e1b35e"],["0x30","0x3e5fda720a64689697ba545dca4a78342"],["0x41","0x5841ffe8cd9ed2148c684bc1f95b6f3eb"],["0x48","0x63c56a4725d0da9aeb71f6b59dd7feba5"],["0x60","0x392789853b94b59bf4e8ac1c3ba02dc82"],["0x108","0xd45538f43b35c9fd6dca3b2ab03bcc41"],["0x180","0x1e7cd09c67c9fb5d1ecbd752c0766e21a"],["0x201","0x767b2c2ec56b52d63581f171d907b2c40"],["0x440","0x71fd92354744e704e5ef065f288e7e116"],["0x480","0x13a8752706c44dc6295b2dc0840c7f4e3"],["0xc00","0x76be41b72b823c01f5a97095947378d92"],["0x1002","0xd69bd21492a069b6654d203c36bf985f"],["0x8001","0x11557a950a64e88382bbf8655d53fc8d9"]]}"#;
        let (curve, target, base) = ecc2k130_index_calculus::validated_profile().unwrap();
        let basis = CheckpointBasis::new().unwrap();
        let mut ordered = std::collections::BTreeMap::new();
        for point in base.points {
            let key = basis.point_key(&point).unwrap();
            let (x, y) = key.split_once(':').unwrap();
            ordered.insert(
                (
                    BigUint::parse_bytes(x.as_bytes(), 16).unwrap(),
                    BigUint::parse_bytes(y.as_bytes(), 16).unwrap(),
                ),
                (key.clone(), point),
            );
        }
        let ordered: Vec<_> = ordered.into_values().collect();
        let indices: HashMap<_, _> = ordered
            .iter()
            .enumerate()
            .map(|(i, (k, _))| (k.clone(), i))
            .collect();
        let inverse = ordered
            .iter()
            .map(|(_, p)| indices[&basis.point_key(&point_neg(p)).unwrap()])
            .collect();
        let points: Vec<_> = ordered.into_iter().map(|(_, p)| p).collect();
        let db = Connection::open_in_memory().unwrap();
        db.execute_batch("CREATE TABLE metadata (name TEXT PRIMARY KEY, value TEXT NOT NULL)")
            .unwrap();
        db.execute("INSERT INTO metadata VALUES ('base', ?1)", [saved])
            .unwrap();
        let campaign = VerifiedCampaign {
            db,
            curve,
            basis,
            target,
            identity: String::new(),
            cursor: crate::cryptanalysis::ecc2k130_checkpoint::PairCursor {
                i: points.len(),
                j: points.len(),
                serial: 0,
                hash: String::new(),
            },
            points,
            inverse,
        };
        let transport = load_transport(&campaign).unwrap();
        let witness = [0, 2, 4];
        let query = campaign.curve.add(
            &campaign.points[0],
            &campaign.curve.add(&campaign.points[2], &campaign.points[4]),
        );
        let row = relation_coefficients(
            &campaign.curve,
            &campaign.points,
            &campaign.inverse,
            &transport,
            witness,
            &query,
        )
        .unwrap();
        let expected = [
            "0",
            "0",
            "0",
            "438537903978869009677176322287177674543",
            "0",
            "0",
            "0",
            "0",
            "0",
            "242026829863007917255143807206232310586",
            "53962472088057254729883789153304676106",
            "0",
            "0",
            "0",
        ];
        assert_eq!(
            row.iter().map(ToString::to_string).collect::<Vec<_>>(),
            expected
        );
        assert!(relation_coefficients(
            &campaign.curve,
            &campaign.points,
            &campaign.inverse,
            &transport,
            [0, 1, 2],
            &query
        )
        .is_err());
        campaign
            .db
            .execute("UPDATE metadata SET value='{}' WHERE name='base'", [])
            .unwrap();
        assert!(load_transport(&campaign).is_err());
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

    #[test]
    fn parallel_search_matches_single_and_rejects_changed_checkpoint() {
        let path = std::env::temp_dir().join(format!(
            "crax-pair-{}-{}.sqlite3",
            std::process::id(),
            std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .unwrap()
                .as_nanos()
        ));
        let db = Connection::open(&path).unwrap();
        db.execute_batch("CREATE TABLE metadata (name TEXT PRIMARY KEY, value TEXT NOT NULL); CREATE TABLE pairs (serial INTEGER PRIMARY KEY, point TEXT, first INTEGER, second INTEGER); CREATE INDEX pair_lookup ON pairs(point);").unwrap();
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
        let inverse = vec![3, 4, 5, 0, 1, 2];
        let mut serial = 0u64;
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
        let state = serde_json::json!({"i":6,"j":6,"serial":serial,"hash":"fixture"}).to_string();
        db.execute("INSERT INTO metadata VALUES ('identity', '\"test\"')", [])
            .unwrap();
        db.execute("INSERT INTO metadata VALUES ('pair_state', ?1)", [&state])
            .unwrap();
        let cursor = serde_json::from_str(&state).unwrap();
        let target = curve.add(&g, &curve.add(&two, &three));
        let campaign = VerifiedCampaign {
            db,
            curve,
            basis,
            target: g.clone(),
            identity: "test".into(),
            points,
            inverse,
            cursor,
        };
        let decomposer = PairDecomposer {
            campaign,
            transport: OrbitTransport {
                representatives: vec![],
                columns: vec![],
            },
        };
        assert_eq!(decomposer.decompose(&target).unwrap(), Some([0, 1, 2]));
        assert_eq!(
            decomposer.decompose_parallel(&target, 4).unwrap(),
            Some([0, 1, 2])
        );
        let missing = decomposer.campaign.curve.mul(&g, &BigUint::from(20u8));
        assert_eq!(
            decomposer.decompose_parallel(&missing, 4).unwrap(),
            decomposer.decompose(&missing).unwrap()
        );
        assert!(decomposer.decompose_parallel(&target, 0).is_err());
        assert!(decomposer.decompose_parallel(&target, 257).is_err());
        decomposer
            .campaign
            .db
            .execute(
                "UPDATE metadata SET value=?1 WHERE name='pair_state'",
                [serde_json::json!({"i":6,"j":6,"serial":serial+1,"hash":"fixture"}).to_string()],
            )
            .unwrap();
        assert!(decomposer.decompose_parallel(&target, 4).is_err());
        drop(decomposer);
        std::fs::remove_file(path).unwrap();
    }
}
