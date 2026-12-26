#![forbid(unsafe_code)]

use std::collections::BTreeMap;
use std::fs;
use std::path::Path;

#[derive(Clone, Debug)]
pub struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    pub fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }

    pub fn next_range(&mut self, bound: u64) -> u64 {
        if bound <= 1 {
            return 0;
        }
        let zone = u64::MAX - (u64::MAX % bound);
        loop {
            let v = self.next_u64();
            if v < zone {
                return v % bound;
            }
        }
    }

    pub fn next_inclusive(&mut self, lo: u64, hi: u64) -> u64 {
        debug_assert!(lo <= hi);
        lo + self.next_range(hi - lo + 1)
    }
}

#[derive(Clone, Debug)]
pub struct SeedConfig {
    pub streams: BTreeMap<String, u64>,
    pub p1_bits: Vec<u32>,
    pub p1_primes_per_bit: usize,
    pub p1_schirokauer_pairs: usize,
    pub p1_rho_width: usize,
    pub p1_rho_restarts: usize,
    pub p2_generic_bits: Vec<u32>,
    pub p2_j0_bits: Vec<u32>,
    pub p2_points_per_curve: usize,
    pub p2_padic_check_points: usize,
    pub p2_anomalous_bits: Vec<u32>,
    pub p2_anomalous_pairs: usize,
    pub p2_anomalous_targets: usize,
    pub p2_e2e_targets: usize,
    pub p2_rho_width: usize,
    pub p2_rho_restarts: usize,
}

fn find_u64_field(text: &str, key: &str) -> Result<u64, String> {
    let needle = format!("\"{key}\"");
    let pos = text
        .find(&needle)
        .ok_or_else(|| format!("missing key {key} in SEEDS.json"))?;
    let rest = &text[pos + needle.len()..];
    let colon = rest
        .find(':')
        .ok_or_else(|| format!("missing colon after {key}"))?;
    let after = rest[colon + 1..].trim_start();
    let end = after
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(after.len());
    after[..end]
        .parse::<u64>()
        .map_err(|e| format!("bad u64 for {key}: {e}"))
}

fn find_u32_array(text: &str, key: &str) -> Result<Vec<u32>, String> {
    let needle = format!("\"{key}\"");
    let pos = text
        .find(&needle)
        .ok_or_else(|| format!("missing array key {key} in SEEDS.json"))?;
    let rest = &text[pos + needle.len()..];
    let lb = rest
        .find('[')
        .ok_or_else(|| format!("missing '[' for {key}"))?;
    let rb = rest[lb..]
        .find(']')
        .ok_or_else(|| format!("missing ']' for {key}"))?;
    let inside = &rest[lb + 1..lb + rb];
    let mut out = Vec::new();
    for part in inside.split(',') {
        let t = part.trim();
        if !t.is_empty() {
            let v = t
                .parse::<u32>()
                .map_err(|e| format!("bad u32 in {key}: {e}"))?;
            out.push(v);
        }
    }
    Ok(out)
}

impl SeedConfig {
    pub fn load(path: &Path) -> Result<Self, String> {
        let text = fs::read_to_string(path).map_err(|e| format!("read SEEDS.json: {e}"))?;
        let stream_keys = [
            "panel1_safe_primes",
            "panel1_targets",
            "panel1_schirokauer_pairs",
            "panel1_rho_walks",
            "panel1_descent_rng",
            "panel2_prime_curves",
            "panel2_cold_points",
            "panel2_fp_matched_samples",
            "panel2_anomalous_curves",
            "panel2_e2e_targets",
            "panel2_ec_rho_walks",
            "panel2_ec_s3_ic",
        ];
        let mut streams = BTreeMap::new();
        for &k in &stream_keys {
            streams.insert(k.to_string(), find_u64_field(&text, k)?);
        }
        // Extract panel1_params & panel2_params sections to disambiguate rho_walk_width
        let p1_pos = text
            .find("\"panel1_params\"")
            .ok_or_else(|| "missing panel1_params".to_string())?;
        let p2_pos = text
            .find("\"panel2_params\"")
            .ok_or_else(|| "missing panel2_params".to_string())?;
        let p1_slice = &text[p1_pos..p2_pos];
        let p2_slice = &text[p2_pos..];
        Ok(Self {
            streams,
            p1_bits: find_u32_array(p1_slice, "bit_lengths")?,
            p1_primes_per_bit: find_u64_field(p1_slice, "primes_per_bit")? as usize,
            p1_schirokauer_pairs: find_u64_field(
                p1_slice,
                "schirokauer_additivity_pairs_per_prime",
            )? as usize,
            p1_rho_width: find_u64_field(p1_slice, "rho_walk_width")? as usize,
            p1_rho_restarts: find_u64_field(p1_slice, "rho_max_restarts")? as usize,
            p2_generic_bits: find_u32_array(&text, "generic")?,
            p2_j0_bits: find_u32_array(&text, "j0")?,
            p2_points_per_curve: find_u64_field(p2_slice, "points_per_curve")? as usize,
            p2_padic_check_points: find_u64_field(p2_slice, "padic_check_points_per_curve")?
                as usize,
            p2_anomalous_bits: find_u32_array(p2_slice, "anomalous_bit_lengths")?,
            p2_anomalous_pairs: find_u64_field(
                p2_slice,
                "anomalous_additivity_pairs_per_curve",
            )? as usize,
            p2_anomalous_targets: find_u64_field(p2_slice, "anomalous_dlp_targets_per_curve")?
                as usize,
            p2_e2e_targets: find_u64_field(p2_slice, "e2e_targets_per_curve")? as usize,
            p2_rho_width: find_u64_field(p2_slice, "rho_walk_width")? as usize,
            p2_rho_restarts: find_u64_field(p2_slice, "rho_max_restarts")? as usize,
        })
    }

    pub fn rng(&self, name: &str) -> SplitMix64 {
        let s = *self
            .streams
            .get(name)
            .unwrap_or_else(|| panic!("unknown stream {name}"));
        SplitMix64::new(s)
    }
}
