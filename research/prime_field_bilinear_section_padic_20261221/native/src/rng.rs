#![forbid(unsafe_code)]

//! Domain-separated SplitMix64 + FNV-1a-64 PRNG implementing frozen `SEEDS.json`.

pub const MASTER_SEED_LO: u64 = 0x0b50_eae2_592b_65e1;
pub const MASTER_SEED_HI: u64 = 0x2026_1221_b439_209e;

#[derive(Clone, Debug)]
pub struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    pub fn from_key(stream: &str, cell: &str, replicate: u64, index: u64) -> Self {
        let key = format!("BILINEAR-PADIC-20261221|{stream}|{cell}|{replicate}|{index}");
        let mut h: u64 = 0xcbf2_9ce4_8422_2325 ^ MASTER_SEED_LO;
        for &b in key.as_bytes() {
            h ^= b as u64;
            h = h.wrapping_mul(0x0100_0000_01b3);
        }
        let mixed = splitmix_step(h ^ MASTER_SEED_HI.rotate_left(17) ^ replicate.wrapping_mul(0x9e37_79b9_7f4a_7c15));
        Self { state: mixed }
    }

    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9e37_79b9_7f4a_7c15);
        splitmix_step(self.state)
    }

    pub fn next_usize(&mut self, bound: usize) -> usize {
        assert!(bound > 0);
        if bound == 1 {
            return 0;
        }
        let b = bound as u64;
        let zone = u64::MAX - (u64::MAX % b);
        loop {
            let r = self.next_u64();
            if r < zone {
                return (r % b) as usize;
            }
        }
    }

    pub fn shuffle<T>(&mut self, slice: &mut [T]) {
        for i in (1..slice.len()).rev() {
            let j = self.next_usize(i + 1);
            slice.swap(i, j);
        }
    }
}

fn splitmix_step(mut z: u64) -> u64 {
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    z ^ (z >> 31)
}
