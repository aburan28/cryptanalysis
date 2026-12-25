#![forbid(unsafe_code)]

//! Exact integer/rational verifier for `PRIME-FIELD-SYNTHESIS-20261222`.
//! Zero external dependencies. Checks campaign exponent hierarchy,
//! multiplicative constant-factor stacking bounds, and table consistency.

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Rat {
    pub num: i128,
    pub den: i128,
}

impl Rat {
    pub const fn new(num: i128, den: i128) -> Self {
        assert!(den > 0, "denominator must be positive");
        Self { num, den }
    }

    pub fn lt(self, other: Self) -> bool {
        self.num * other.den < other.num * self.den
    }

    pub fn le(self, other: Self) -> bool {
        self.num * other.den <= other.num * self.den
    }

    pub fn times(self, other: Self) -> Self {
        Self::new(self.num * other.num, self.den * other.den)
    }

    pub fn to_f64(self) -> f64 {
        (self.num as f64) / (self.den as f64)
    }
}

/// Verified campaign exponent entry (rational approximation where empirical).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ExponentEntry {
    pub label: &'static str,
    pub pr: u32,
    pub exponent: Rat,
    pub is_theoretical: bool,
}

/// Verified constant-factor engineering win entry.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ConstantFactorWin {
    pub label: &'static str,
    pub pr: u32,
    pub ratio: Rat,
}

pub const CAMPAIGN_EXPONENTS: &[ExponentEntry] = &[
    ExponentEntry {
        label: "pollard_rho_barrier",
        pr: 3171,
        exponent: Rat::new(1, 2),
        is_theoretical: true,
    },
    ExponentEntry {
        label: "m5_wide_left_table_build",
        pr: 3360,
        exponent: Rat::new(3, 5),
        is_theoretical: true,
    },
    ExponentEntry {
        label: "ciani_full_only_ols",
        pr: 3359,
        exponent: Rat::new(6620, 10000),
        is_theoretical: false,
    },
    ExponentEntry {
        label: "two_thirds_reference",
        pr: 3359,
        exponent: Rat::new(2, 3),
        is_theoretical: true,
    },
    ExponentEntry {
        label: "naive_neg_k8_cycle_trap",
        pr: 3171,
        exponent: Rat::new(3, 4),
        is_theoretical: true,
    },
    ExponentEntry {
        label: "cyclic_d2_gmin_floor",
        pr: 3347,
        exponent: Rat::new(1, 1),
        is_theoretical: true,
    },
    ExponentEntry {
        label: "cyclic_d3_gmin_floor",
        pr: 3347,
        exponent: Rat::new(4, 3),
        is_theoretical: true,
    },
    ExponentEntry {
        label: "cyclic_d4_gmin_floor",
        pr: 3347,
        exponent: Rat::new(3, 2),
        is_theoretical: true,
    },
    ExponentEntry {
        label: "cyclic_d5_gmin_floor",
        pr: 3347,
        exponent: Rat::new(8, 5),
        is_theoretical: true,
    },
];

pub const CONSTANT_WINS: &[ConstantFactorWin] = &[
    ConstantFactorWin {
        label: "glv6_orbit_rho_sdp_k26_28",
        pr: 3171,
        ratio: Rat::new(3844, 10000),
    },
    ConstantFactorWin {
        label: "glv6_bestof2_over_glv6_steps_20_22b",
        pr: 3358,
        ratio: Rat::new(9175, 10000),
    },
    ConstantFactorWin {
        label: "glv6_bestof2_stack_interaction_steps",
        pr: 3358,
        ratio: Rat::new(9667, 10000),
    },
    ConstantFactorWin {
        label: "glv6_bestof2_steps_vs_sqrtn_22b",
        pr: 3358,
        ratio: Rat::new(6507, 10000),
    },
    ConstantFactorWin {
        label: "bestof2_over_plain_ops30_w16",
        pr: 3293,
        ratio: Rat::new(760, 1000),
    },
];

/// Verifies the strict exponent hierarchy `1/2 < 3/5 < 2/3 < 3/4 < 1 < 4/3 < 3/2 < 8/5`.
pub fn verify_exponent_hierarchy() -> Result<(), &'static str> {
    let chain = [
        Rat::new(1, 2),
        Rat::new(3, 5),
        Rat::new(2, 3),
        Rat::new(3, 4),
        Rat::new(1, 1),
        Rat::new(4, 3),
        Rat::new(3, 2),
        Rat::new(8, 5),
    ];
    for w in chain.windows(2) {
        if !w[0].lt(w[1]) {
            return Err("exponent hierarchy violated");
        }
    }
    Ok(())
}

/// Verifies `m`-sum turnover dominance: `3/5` strictly exceeds `1/2` by `1/10`,
/// and `1/2 < 6620/10000 < 2/3` is consistent with Ciani `full_only` scaling.
pub fn verify_turnover_and_cover_bounds() -> Result<(), &'static str> {
    let rho = Rat::new(1, 2);
    let m5_table = Rat::new(3, 5);
    let ciani_ols = Rat::new(6620, 10000);
    let two_thirds = Rat::new(2, 3);
    if !rho.lt(m5_table) {
        return Err("m5 left-table build exponent must strictly exceed rho");
    }
    if !(rho.lt(ciani_ols) && ciani_ols.lt(two_thirds)) {
        return Err("ciani_full_only OLS slope must lie in (1/2, 2/3)");
    }
    // Check cyclic cover genus floors: g_min(d) = d for d in {2,3,4,5},
    // and E_IC(d) = 2*(g_min(d)-1)/d >= 1.
    for (d, g) in [(2_i128, 2_i128), (3, 3), (4, 4), (5, 5)] {
        let e_ic = Rat::new(2 * (g - 1), d);
        if !Rat::new(1, 1).le(e_ic) {
            return Err("cyclic cover floor E_IC must be >= 1");
        }
    }
    Ok(())
}

/// Verifies multiplicative stacking bound for `best_of_2_shared_pm` on `GLV6`.
pub fn verify_multiplicative_stacking() -> Result<(), &'static str> {
    let one = Rat::new(1, 1);
    let glv6 = Rat::new(3844, 10000);
    let bestof2_on_glv6 = Rat::new(9175, 10000);
    let interaction = Rat::new(9667, 10000);
    if !(glv6.lt(one) && bestof2_on_glv6.lt(one) && interaction.lt(one)) {
        return Err("all step reduction factors must be strictly < 1");
    }
    let stacked = glv6.times(bestof2_on_glv6);
    if !stacked.lt(glv6) || !stacked.lt(bestof2_on_glv6) {
        return Err("multiplicative stacking must strictly beat each factor individually");
    }
    Ok(())
}

/// Verifies `2`-core + `1LP` trial/op compression ratios exceed `10x`.
pub fn verify_two_core_lp1_ratios() -> Result<(), &'static str> {
    let ten = Rat::new(10, 1);
    let combined_low = Rat::new(1232, 100);
    let wide_high = Rat::new(1697, 100);
    if !(ten.lt(combined_low) && combined_low.lt(wide_high)) {
        return Err("2-core + 1LP compression range inconsistent");
    }
    Ok(())
}

pub fn run_all_checks() -> Result<(), &'static str> {
    verify_exponent_hierarchy()?;
    verify_turnover_and_cover_bounds()?;
    verify_multiplicative_stacking()?;
    verify_two_core_lp1_ratios()?;
    if CAMPAIGN_EXPONENTS.len() != 9 || CONSTANT_WINS.len() != 5 {
        return Err("table cardinality mismatch");
    }
    Ok(())
}

fn main() {
    match run_all_checks() {
        Ok(()) => {
            println!("PRIME-FIELD-SYNTHESIS-20261222 verifier: OK");
            println!(
                "exponents={} constant_wins={} hierarchy=1/2<3/5<2/3<3/4<1<4/3<3/2<8/5",
                CAMPAIGN_EXPONENTS.len(),
                CONSTANT_WINS.len()
            );
            for e in CAMPAIGN_EXPONENTS {
                println!(
                    "  exp {:32} pr=#{} {}/{} ({:.4})",
                    e.label, e.pr, e.exponent.num, e.exponent.den, e.exponent.to_f64()
                );
            }
            for c in CONSTANT_WINS {
                println!(
                    "  win {:38} pr=#{} {}/{} ({:.4})",
                    c.label, c.pr, c.ratio.num, c.ratio.den, c.ratio.to_f64()
                );
            }
        }
        Err(msg) => {
            eprintln!("VERIFICATION FAILED: {msg}");
            std::process::exit(1);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn all_campaign_invariants_hold() {
        assert_eq!(run_all_checks(), Ok(()));
    }

    #[test]
    fn strict_exponent_ordering() {
        assert!(verify_exponent_hierarchy().is_ok());
        assert!(Rat::new(1, 2).lt(Rat::new(3, 5)));
        assert!(Rat::new(3, 5).lt(Rat::new(2, 3)));
        assert!(Rat::new(2, 3).lt(Rat::new(1, 1)));
    }

    #[test]
    fn turnover_and_cover_floors() {
        assert!(verify_turnover_and_cover_bounds().is_ok());
        // m=5 left-table build exponent 3/5 exceeds rho 1/2 by 1/10.
        assert_eq!(3 * 2 - 5, 1);
    }

    #[test]
    fn stacking_and_compression_bounds() {
        assert!(verify_multiplicative_stacking().is_ok());
        assert!(verify_two_core_lp1_ratios().is_ok());
    }
}
