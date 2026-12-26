#![forbid(unsafe_code)]

use std::collections::BTreeMap;
use std::fs;
use std::path::Path;

/// Deterministic SplitMix64 PRNG matching `splitmix64-v1` in SEEDS.json.
#[derive(Clone, Debug)]
pub struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    pub fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    #[inline]
    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }

    #[inline]
    pub fn gen_range(&mut self, bound: u64) -> u64 {
        assert!(bound > 0);
        let zone = u64::MAX - (u64::MAX % bound);
        loop {
            let v = self.next_u64();
            if v < zone {
                return v % bound;
            }
        }
    }

    #[inline]
    pub fn gen_range_usize(&mut self, bound: usize) -> usize {
        self.gen_range(bound as u64) as usize
    }

    pub fn shuffle<T>(&mut self, slice: &mut [T]) {
        for i in (1..slice.len()).rev() {
            let j = self.gen_range_usize(i + 1);
            slice.swap(i, j);
        }
    }
}

/// Parsed seed manifest from `SEEDS.json` (zero-dep exact integer parser).
#[derive(Clone, Debug)]
pub struct SeedManifest {
    pub master_seed: u64,
    pub streams: BTreeMap<String, u64>,
    pub curves_per_class: usize,
    pub bit_schedule: Vec<(u32, usize)>,
    pub permutation_replicates: usize,
}

impl SeedManifest {
    pub fn load(path: &Path) -> Result<Self, String> {
        let text = fs::read_to_string(path)
            .map_err(|e| format!("failed to read {}: {}", path.display(), e))?;
        let mut streams = BTreeMap::new();
        let stream_keys = [
            "class_a_anomalous_gen",
            "class_b_mnt_k346_gen",
            "class_c_j0_cm_gen",
            "class_d_generic_ref_gen",
            "class_d_aa_null_gen",
            "i1_qtt_null_and_controls",
            "i2_charsum_fb_and_null",
            "i3_poly_rank_multipliers",
            "i4_sumset_fb_and_targets",
            "i5_smart_ecdlp_targets",
            "i6_mov_tate_pairing",
            "permutation_tests",
        ];
        let master_seed = extract_u64(&text, "master_seed")?;
        for k in stream_keys {
            streams.insert(k.to_string(), extract_u64(&text, k)?);
        }
        let curves_per_class = extract_u64(&text, "curves_per_class")? as usize;
        let permutation_replicates = extract_u64(&text, "permutation_replicates")? as usize;
        let bit_schedule = vec![
            (12, extract_u64(&text, "12")? as usize),
            (13, extract_u64(&text, "13")? as usize),
            (14, extract_u64(&text, "14")? as usize),
            (15, extract_u64(&text, "15")? as usize),
            (16, extract_u64(&text, "16")? as usize),
        ];
        let sum: usize = bit_schedule.iter().map(|&(_, c)| c).sum();
        if sum != curves_per_class {
            return Err(format!(
                "bit schedule sum {} != curves_per_class {}",
                sum, curves_per_class
            ));
        }
        Ok(Self {
            master_seed,
            streams,
            curves_per_class,
            bit_schedule,
            permutation_replicates,
        })
    }

    pub fn rng(&self, name: &str) -> SplitMix64 {
        let seed = *self
            .streams
            .get(name)
            .unwrap_or_else(|| panic!("missing stream seed {}", name));
        SplitMix64::new(seed)
    }
}

fn extract_u64(json: &str, key: &str) -> Result<u64, String> {
    let pat = format!("\"{}\"", key);
    let idx = json
        .find(&pat)
        .ok_or_else(|| format!("missing key {} in SEEDS.json", key))?;
    let rest = &json[idx + pat.len()..];
    let colon = rest
        .find(':')
        .ok_or_else(|| format!("malformed key {} in SEEDS.json", key))?;
    let after = rest[colon + 1..].trim_start();
    let end = after
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(after.len());
    after[..end]
        .parse::<u64>()
        .map_err(|e| format!("failed to parse u64 for {}: {}", key, e))
}
