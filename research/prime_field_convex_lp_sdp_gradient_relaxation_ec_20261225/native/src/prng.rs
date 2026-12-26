//! Deterministic SplitMix64 PRNG and zero-dependency SEEDS.json parser.

use std::collections::BTreeMap;

#[derive(Clone, Debug)]
pub struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    pub fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    pub fn gen_range_u64(&mut self, lo: u64, hi_excl: u64) -> u64 {
        assert!(hi_excl > lo, "invalid range");
        let span = hi_excl - lo;
        lo + (self.next_u64() % span)
    }

    pub fn next_f64(&mut self) -> f64 {
        // Uniform in [0, 1) with 53-bit precision
        ((self.next_u64() >> 11) as f64) * (1.0 / ((1u64 << 53) as f64))
    }

    pub fn shuffle<T>(&mut self, slice: &mut [T]) {
        let n = slice.len();
        if n <= 1 {
            return;
        }
        for i in (1..n).rev() {
            let j = (self.next_u64() as usize) % (i + 1);
            slice.swap(i, j);
        }
    }
}

#[derive(Clone, Debug)]
pub struct SeedsManifest {
    pub streams: BTreeMap<String, u64>,
    pub panel1a_bit_schedule: Vec<u32>,
    pub panel1b_num_instances: usize,
    pub panel1b_dim_n: usize,
    pub panel1b_measurements_m: usize,
    pub panel1b_sparsity_wt: usize,
    pub panel1b_max_iters: usize,
    pub panel2_bit_schedule: Vec<u32>,
    pub panel3a_primes: Vec<u64>,
    pub panel3a_null_perms: usize,
    pub panel3b_bit_schedule: Vec<u32>,
    pub panel3b_targets_per_curve: usize,
    pub panel3b_probes_per_curve: usize,
    pub panel3b_rho_width: usize,
}

impl SeedsManifest {
    pub fn stream(&self, key: &str) -> u64 {
        *self
            .streams
            .get(key)
            .unwrap_or_else(|| panic!("missing stream key in SEEDS.json: {key}"))
    }

    pub fn parse(src: &str) -> Result<Self, String> {
        let mut streams = BTreeMap::new();
        let streams_block = extract_object(src, "\"streams\"")?;
        for entry in streams_block.split(',') {
            let entry = entry.trim();
            if entry.is_empty() {
                continue;
            }
            if let Some((k, v)) = entry.split_once(':') {
                let key = k.trim().trim_matches('"').to_string();
                let val = v
                    .trim()
                    .parse::<u64>()
                    .map_err(|e| format!("bad stream u64 for {key}: {e}"))?;
                streams.insert(key, val);
            }
        }

        let panel1a_bit_schedule = parse_u32_array(extract_array(src, "\"panel1a_bit_schedule\"")?)?;
        let p1b = extract_object(src, "\"panel1b_params\"")?;
        let panel1b_num_instances = parse_usize_field(&p1b, "\"num_instances\"")?;
        let panel1b_dim_n = parse_usize_field(&p1b, "\"dim_n\"")?;
        let panel1b_measurements_m = parse_usize_field(&p1b, "\"measurements_m\"")?;
        let panel1b_sparsity_wt = parse_usize_field(&p1b, "\"sparsity_wt\"")?;
        let panel1b_max_iters = parse_usize_field(&p1b, "\"max_iters\"")?;

        let panel2_bit_schedule = parse_u32_array(extract_array(src, "\"panel2_bit_schedule\"")?)?;

        let p3a = extract_object(src, "\"panel3a_params\"")?;
        let panel3a_primes = parse_u64_array(extract_array(&p3a, "\"primes\"")?)?;
        let panel3a_null_perms = parse_usize_field(&p3a, "\"null_permutations_per_curve\"")?;

        let p3b = extract_object(src, "\"panel3b_params\"")?;
        let panel3b_bit_schedule = parse_u32_array(extract_array(&p3b, "\"bit_schedule\"")?)?;
        let panel3b_targets_per_curve = parse_usize_field(&p3b, "\"targets_per_curve\"")?;
        let panel3b_probes_per_curve = parse_usize_field(&p3b, "\"probes_per_curve\"")?;
        let panel3b_rho_width = parse_usize_field(&p3b, "\"rho_walk_width\"")?;

        Ok(Self {
            streams,
            panel1a_bit_schedule,
            panel1b_num_instances,
            panel1b_dim_n,
            panel1b_measurements_m,
            panel1b_sparsity_wt,
            panel1b_max_iters,
            panel2_bit_schedule,
            panel3a_primes,
            panel3a_null_perms,
            panel3b_bit_schedule,
            panel3b_targets_per_curve,
            panel3b_probes_per_curve,
            panel3b_rho_width,
        })
    }
}

fn extract_delimited(src: &str, key: &str, open: char, close: char) -> Result<String, String> {
    let idx = src
        .find(key)
        .ok_or_else(|| format!("missing key {key} in SEEDS.json"))?;
    let rest = &src[idx + key.len()..];
    let start = rest
        .find(open)
        .ok_or_else(|| format!("missing '{open}' after {key}"))?;
    let mut depth = 0i32;
    for (i, ch) in rest[start..].char_indices() {
        if ch == open {
            depth += 1;
        } else if ch == close {
            depth -= 1;
            if depth == 0 {
                return Ok(rest[start + 1..start + i].to_string());
            }
        }
    }
    Err(format!("unclosed '{open}' for {key}"))
}

fn extract_object(src: &str, key: &str) -> Result<String, String> {
    extract_delimited(src, key, '{', '}')
}

fn extract_array(src: &str, key: &str) -> Result<String, String> {
    extract_delimited(src, key, '[', ']')
}

fn parse_u32_array(body: String) -> Result<Vec<u32>, String> {
    body.split(',')
        .map(|s| s.trim())
        .filter(|s| !s.is_empty())
        .map(|s| s.parse::<u32>().map_err(|e| format!("bad u32 '{s}': {e}")))
        .collect()
}

fn parse_u64_array(body: String) -> Result<Vec<u64>, String> {
    body.split(',')
        .map(|s| s.trim())
        .filter(|s| !s.is_empty())
        .map(|s| s.parse::<u64>().map_err(|e| format!("bad u64 '{s}': {e}")))
        .collect()
}

fn parse_usize_field(obj: &str, key: &str) -> Result<usize, String> {
    let idx = obj
        .find(key)
        .ok_or_else(|| format!("missing field {key}"))?;
    let rest = &obj[idx + key.len()..];
    let colon = rest
        .find(':')
        .ok_or_else(|| format!("missing ':' after {key}"))?;
    let after = rest[colon + 1..].trim_start();
    let end = after
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(after.len());
    after[..end]
        .parse::<usize>()
        .map_err(|e| format!("bad usize for {key}: {e}"))
}
