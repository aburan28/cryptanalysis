#![forbid(unsafe_code)]

//! Exact leading-term exTNFS/STNFS L_{p^k}[1/3, c] target-field security recost.

#[derive(Clone, Debug)]
pub struct CurveAuditRow {
    pub name: &'static str,
    pub p_bits: u32,
    pub r_bits: u32,
    pub k: Option<u32>, // None means generic k ~ r - 1 >> 10^76
    pub log2_q: Option<u32>,
    pub rho_bits: f64,
    pub l_stnfs_48_9: Option<f64>,
    pub l_gnfs_64_9: Option<f64>,
    pub l_kb_32_9: Option<f64>,
    pub min_sec_bits_48_9: f64,
    pub bottleneck: &'static str,
    pub below_80_stnfs: bool,
    pub below_80_kb: bool,
}

pub fn l_bits(log2_q: f64, c: f64) -> f64 {
    let ln2 = 2.0f64.ln();
    let ln_q = log2_q * ln2;
    let ln_ln_q = ln_q.ln();
    (c / ln2) * ln_q.cbrt() * (ln_ln_q * ln_ln_q).cbrt()
}

pub fn audit_curves() -> Vec<CurveAuditRow> {
    let c_stnfs = (48.0f64 / 9.0f64).cbrt();
    let c_gnfs = (64.0f64 / 9.0f64).cbrt();
    let c_kb = (32.0f64 / 9.0f64).cbrt();

    let specs: &[(&str, u32, u32, Option<u32>)] = &[
        ("BN254", 254, 254, Some(12)),
        ("BLS12-381", 381, 255, Some(12)),
        ("BLS12-377", 377, 253, Some(12)),
        ("BW6-761", 761, 377, Some(6)),
        ("MNT4-298", 298, 298, Some(4)),
        ("MNT6-298", 298, 298, Some(6)),
        ("P-256", 256, 256, None),
    ];

    let mut rows = Vec::with_capacity(specs.len());
    for &(name, p_bits, r_bits, k_opt) in specs {
        let rho_bits = (r_bits as f64) / 2.0;
        if let Some(k) = k_opt {
            let log2_q = k * p_bits;
            let l48 = l_bits(log2_q as f64, c_stnfs);
            let l64 = l_bits(log2_q as f64, c_gnfs);
            let l32 = l_bits(log2_q as f64, c_kb);
            let min_sec = rho_bits.min(l48);
            let bottleneck = if l48 < rho_bits { "target_field" } else { "pollard_rho" };
            rows.push(CurveAuditRow {
                name,
                p_bits,
                r_bits,
                k: Some(k),
                log2_q: Some(log2_q),
                rho_bits,
                l_stnfs_48_9: Some(l48),
                l_gnfs_64_9: Some(l64),
                l_kb_32_9: Some(l32),
                min_sec_bits_48_9: min_sec,
                bottleneck,
                below_80_stnfs: l48 < 80.0,
                below_80_kb: l32 < 80.0,
            });
        } else {
            rows.push(CurveAuditRow {
                name,
                p_bits,
                r_bits,
                k: None,
                log2_q: None,
                rho_bits,
                l_stnfs_48_9: None,
                l_gnfs_64_9: None,
                l_kb_32_9: None,
                min_sec_bits_48_9: rho_bits,
                bottleneck: "pollard_rho",
                below_80_stnfs: false,
                below_80_kb: false,
            });
        }
    }
    rows
}
