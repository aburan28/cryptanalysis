#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct Lit {
    pub var: u16,
    pub pos: bool,
}

impl Lit {
    #[inline]
    pub const fn pos(var: u16) -> Self {
        Self { var, pos: true }
    }

    #[inline]
    pub const fn neg(var: u16) -> Self {
        Self { var, pos: false }
    }

    #[inline]
    pub const fn not(self) -> Self {
        Self {
            var: self.var,
            pos: !self.pos,
        }
    }

    #[inline]
    pub const fn code(self) -> usize {
        ((self.var as usize) << 1) | (self.pos as usize)
    }

    #[inline]
    pub fn dimacs(self) -> i32 {
        let v = i32::from(self.var) + 1;
        if self.pos {
            v
        } else {
            -v
        }
    }
}

/// Canonical duplicate-free sorted clause; `None` represents a tautology `(x v ~x)`.
pub fn normalize_clause(mut lits: Vec<Lit>) -> Option<Vec<Lit>> {
    lits.sort_unstable();
    lits.dedup();
    for w in lits.windows(2) {
        if w[0].var == w[1].var && w[0].pos != w[1].pos {
            return None;
        }
    }
    Some(lits)
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum GroupMode {
    /// `G = S_3` permuting the 3 slots (`|G| = 6`).
    S3Only,
    /// `G = S_3 x Z/B Z` permuting the 3 slots and cyclically shifting indices mod `B` (`|G| = 6 B`).
    S3xZB,
}

pub const S3_PERMS: [[usize; 3]; 6] = [
    [0, 1, 2],
    [0, 2, 1],
    [1, 0, 2],
    [1, 2, 0],
    [2, 0, 1],
    [2, 1, 0],
];

#[inline]
pub fn indicator_var(slot: usize, idx: usize, b_size: usize) -> u16 {
    debug_assert!(slot < 3 && idx < b_size);
    (slot * b_size + idx) as u16
}

#[inline]
pub fn act_var(var: u16, perm: [usize; 3], shift: usize, b_size: usize) -> u16 {
    let v = var as usize;
    let slot = v / b_size;
    let idx = v % b_size;
    debug_assert!(slot < 3);
    let new_slot = perm[slot];
    let new_idx = (idx + shift) % b_size;
    indicator_var(new_slot, new_idx, b_size)
}

pub fn act_clause(clause: &[Lit], perm: [usize; 3], shift: usize, b_size: usize) -> Vec<Lit> {
    let mut mapped: Vec<Lit> = clause
        .iter()
        .map(|&l| Lit {
            var: act_var(l.var, perm, shift, b_size),
            pos: l.pos,
        })
        .collect();
    mapped.sort_unstable();
    mapped.dedup();
    mapped
}

/// Computes the canonical (lexicographically minimal) orbit representative of `clause` under `G`.
pub fn canonical_rep(clause: &[Lit], b_size: usize, mode: GroupMode) -> Vec<Lit> {
    let shifts = match mode {
        GroupMode::S3Only => 1,
        GroupMode::S3xZB => b_size,
    };
    let mut best: Option<Vec<Lit>> = None;
    for &perm in &S3_PERMS {
        for shift in 0..shifts {
            let img = act_clause(clause, perm, shift, b_size);
            match &best {
                None => best = Some(img),
                Some(cur) => {
                    if img < *cur {
                        best = Some(img);
                    }
                }
            }
        }
    }
    best.unwrap_or_else(|| clause.to_vec())
}

/// Expands a clause representative `rep` into its exact deduplicated `G`-orbit (`|G| / |Stab_G(rep)|` clauses).
pub fn expand_orbit(rep: &[Lit], b_size: usize, mode: GroupMode) -> Vec<Vec<Lit>> {
    let shifts = match mode {
        GroupMode::S3Only => 1,
        GroupMode::S3xZB => b_size,
    };
    let mut orbit = Vec::with_capacity(6 * shifts);
    for &perm in &S3_PERMS {
        for shift in 0..shifts {
            orbit.push(act_clause(rep, perm, shift, b_size));
        }
    }
    orbit.sort_unstable();
    orbit.dedup();
    orbit
}

/// Slot permutation action on binary-index variables `var = slot * bits_per_slot + bit`.
pub fn canonical_rep_binary_s3(clause: &[Lit], bits_per_slot: usize) -> Vec<Lit> {
    let mut best: Option<Vec<Lit>> = None;
    for &perm in &S3_PERMS {
        let mut mapped: Vec<Lit> = clause
            .iter()
            .map(|&l| {
                let v = l.var as usize;
                let slot = v / bits_per_slot;
                let bit = v % bits_per_slot;
                Lit {
                    var: (perm[slot] * bits_per_slot + bit) as u16,
                    pos: l.pos,
                }
            })
            .collect();
        mapped.sort_unstable();
        mapped.dedup();
        match &best {
            None => best = Some(mapped),
            Some(cur) => {
                if mapped < *cur {
                    best = Some(mapped);
                }
            }
        }
    }
    best.unwrap_or_else(|| clause.to_vec())
}
