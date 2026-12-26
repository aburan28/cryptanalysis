//! Build script for the suite.
//!
//! Its unconditional job is small: it emits the link argument that makes
//! the `ca-icx` binary non-PIE (increment 43; see the comment at the
//! `rustc-link-arg-bin` line in `main`).  Everything else is optional:
//! with the `gpu-emulator` feature it compiles
//! the GPU kernel's source, `cuda/f4_gf2_device.cuh`, as C through
//! `cuda/f4_gf2_emulate.c` and links it, so the tests run the device
//! algorithm on the host.  It uses the system C compiler (`CC`, else `cc`)
//! and `ar` directly rather than a build dependency.  Without the
//! feature the GPU part does nothing, and the CUDA backend never needs
//! it: libcuda and NVRTC are opened at run time.
//!
//! With the `fplll` feature it also compiles `csrc/fplll_shim.cpp` with the
//! system C++ compiler (`CXX`, else `c++`) and links libfplll, libmpfr and
//! libgmp DYNAMICALLY (fplll is LGPL-2.1+, this crate is MIT: never link it
//! statically or vendor it).  `FPLLL_LIB_DIR` / `FPLLL_INCLUDE_DIR` point at
//! a non-system install.

use std::env;
use std::path::PathBuf;
use std::process::Command;

fn main() {
    println!("cargo:rerun-if-changed=build.rs");
    println!("cargo:rerun-if-env-changed=RUSTC");
    // Increment 43: link the `ca-icx` binary non-PIE.  A PIE executable
    // carries a relocation table for every relative address in the image
    // that ld.so must process at startup (~1.4M instructions on this
    // host, measurable as a fixed adder on every run); non-PIE resolves
    // those at link time, leaving only the dynamic-import relocations.
    // Scoped to the one binary target with `rustc-link-arg-bin`, so proc
    // macros and build scripts keep the default PIC linking and the
    // build commands in AGENTS.md and CI are unchanged.  Measured
    // same-session A/B against the PIE head: deg-23 −84.0K instructions
    // (−0.14%), deg-13 −85.4K (−1.71%), `--help` startup −84K (−6.2%);
    // outputs, counters and `s` identical (the runtime code is the same;
    // only the link layout differs).
    println!("cargo:rustc-link-arg-bin=ca-icx=-no-pie");
    // Increment 63: the pinned-ratios table is generated into OUT_DIR as
    // a compile-time lookup.  The runtime path parsed the embedded
    // document once per process (~200K instructions — ~6% of the
    // degree-13 run); the lookup is a linear scan of a const table.
    println!("cargo:rerun-if-changed=docs/ic/calibration.json");
    emit_pinned_ratios();
    // AVX-512 target features and intrinsics are stable from Rust 1.89,
    // above the crate's MSRV (1.87): the AVX-512 kernels compile only when
    // the toolchain has them, and older toolchains take the AVX2 / scalar
    // paths, which compute the same values.
    if rustc_minor().is_some_and(|minor| minor >= 89) {
        println!("cargo:rustc-cfg=suite_avx512");
    }
    println!("cargo:rerun-if-changed=cuda/f4_gf2_device.cuh");
    println!("cargo:rerun-if-changed=cuda/f4_gf2_echelon.cuh");
    println!("cargo:rerun-if-changed=cuda/f4_gf2_emulate.c");
    println!("cargo:rerun-if-env-changed=CC");
    println!("cargo:rerun-if-env-changed=AR");
    println!("cargo:rerun-if-changed=csrc/fplll_shim.cpp");
    println!("cargo:rerun-if-env-changed=CXX");
    println!("cargo:rerun-if-env-changed=FPLLL_LIB_DIR");
    println!("cargo:rerun-if-env-changed=FPLLL_INCLUDE_DIR");
    if env::var_os("CARGO_FEATURE_FPLLL").is_some() {
        build_fplll_shim();
    }
    if env::var_os("CARGO_FEATURE_GPU_EMULATOR").is_none() {
        return;
    }
    let out = PathBuf::from(env::var("OUT_DIR").expect("OUT_DIR"));
    let obj = out.join("f4_gf2_emulate.o");
    let cc = env::var("CC").unwrap_or_else(|_| "cc".into());
    let status = Command::new(&cc)
        .args(["-std=c11", "-O2", "-fPIC", "-Wall", "-Wextra", "-c"])
        .arg("cuda/f4_gf2_emulate.c")
        .arg("-o")
        .arg(&obj)
        .status()
        .unwrap_or_else(|e| panic!("cannot run the C compiler {cc:?}: {e}"));
    assert!(status.success(), "compiling cuda/f4_gf2_emulate.c failed");
    let lib = out.join("libf4_gf2_emulate.a");
    let _ = std::fs::remove_file(&lib);
    let ar = env::var("AR").unwrap_or_else(|_| "ar".into());
    let status = Command::new(&ar)
        .arg("crs")
        .arg(&lib)
        .arg(&obj)
        .status()
        .unwrap_or_else(|e| panic!("cannot run {ar:?}: {e}"));
    assert!(status.success(), "archiving the emulator failed");
    println!("cargo:rustc-link-search=native={}", out.display());
    println!("cargo:rustc-link-lib=static=f4_gf2_emulate");
}

/// Compile `csrc/fplll_shim.cpp` into a static shim archive (the shim only,
/// never fplll) and link the system fplll, mpfr and gmp dynamically.
fn build_fplll_shim() {
    let out = PathBuf::from(env::var("OUT_DIR").expect("OUT_DIR"));
    let obj = out.join("fplll_shim.o");
    let cxx = env::var("CXX").unwrap_or_else(|_| "c++".into());
    let mut cmd = Command::new(&cxx);
    cmd.args(["-std=c++11", "-O2", "-fPIC", "-Wall", "-Wextra", "-c"]);
    if let Some(dir) = env::var_os("FPLLL_INCLUDE_DIR") {
        cmd.arg("-I").arg(dir);
    } else if let Ok(o) = Command::new("pkg-config")
        .args(["--cflags", "fplll"])
        .output()
    {
        if o.status.success() {
            for flag in String::from_utf8_lossy(&o.stdout).split_whitespace() {
                cmd.arg(flag);
            }
        }
    }
    let status = cmd
        .arg("csrc/fplll_shim.cpp")
        .arg("-o")
        .arg(&obj)
        .status()
        .unwrap_or_else(|e| panic!("cannot run the C++ compiler {cxx:?}: {e}"));
    assert!(
        status.success(),
        "compiling csrc/fplll_shim.cpp failed (feature `fplll` needs libfplll-dev, libgmp-dev, libmpfr-dev)"
    );
    let lib = out.join("libfplll_shim.a");
    let _ = std::fs::remove_file(&lib);
    let ar = env::var("AR").unwrap_or_else(|_| "ar".into());
    let status = Command::new(&ar)
        .arg("crs")
        .arg(&lib)
        .arg(&obj)
        .status()
        .unwrap_or_else(|e| panic!("cannot run {ar:?}: {e}"));
    assert!(status.success(), "archiving the fplll shim failed");
    println!("cargo:rustc-link-search=native={}", out.display());
    println!("cargo:rustc-link-lib=static=fplll_shim");
    if let Some(dir) = env::var_os("FPLLL_LIB_DIR") {
        println!(
            "cargo:rustc-link-search=native={}",
            PathBuf::from(dir).display()
        );
    }
    // The shim is C++: its objects need the C++ runtime.
    println!("cargo:rustc-link-lib=dylib=stdc++");
    println!("cargo:rustc-link-lib=dylib=fplll");
    println!("cargo:rustc-link-lib=dylib=mpfr");
    println!("cargo:rustc-link-lib=dylib=gmp");
}

/// The minor version of the compiler building the crate (`rustc 1.MINOR.x`),
/// or `None` if it cannot be read.
fn rustc_minor() -> Option<u32> {
    let rustc = env::var("RUSTC").unwrap_or_else(|_| "rustc".into());
    let out = Command::new(rustc).arg("--version").output().ok()?;
    let text = String::from_utf8(out.stdout).ok()?;
    let version = text.split_whitespace().nth(1)?;
    let mut parts = version.split('.');
    if parts.next()? != "1" {
        return None;
    }
    parts.next()?.parse().ok()
}

// ── The pinned-ratios table generator (increment 63) ───────────────
//
// `docs/ic/calibration.json` is the repository's pinned-ratios table:
// per regime/instance, the dimensionless conversion ratios the report
// prices with.  The runtime path embedded the document and parsed it
// once per process; this generator turns it into a compile-time const
// lookup instead, and the runtime pays only the scan.  The extraction
// is strict — anything other than the exact object-of-objects-of-
// numbers shape panics the build, so a malformed table can never ship
// silently.

/// Read a JSON string literal at `pos` (which must point at the open
/// quote), returning the unescaped value and the position after the
/// close quote.
fn json_string(text: &str, pos: usize) -> Option<(String, usize)> {
    let bytes = text.as_bytes();
    if *bytes.get(pos)? != b'"' {
        return None;
    }
    let mut i = pos + 1;
    let mut out = String::new();
    loop {
        let b = *bytes.get(i)?;
        match b {
            b'"' => return Some((out, i + 1)),
            b'\\' => {
                let e = *bytes.get(i + 1)?;
                match e {
                    b'"' => out.push('"'),
                    b'\\' => out.push('\\'),
                    b'n' => out.push('\n'),
                    b't' => out.push('\t'),
                    b'r' => out.push('\r'),
                    _ => return None,
                }
                i += 2;
            }
            _ => {
                // Multi-byte UTF-8: copy the whole code point through.
                let len = utf8_len(b);
                let end = i + len;
                out.push_str(text.get(i..end)?);
                i = end;
            }
        }
    }
}

fn utf8_len(b: u8) -> usize {
    if b < 0x80 {
        1
    } else if b >> 5 == 0b110 {
        2
    } else if b >> 4 == 0b1110 {
        3
    } else {
        4
    }
}

fn skip_ws(text: &str, mut pos: usize) -> usize {
    let bytes = text.as_bytes();
    while matches!(bytes.get(pos), Some(b' ' | b'\t' | b'\n' | b'\r')) {
        pos += 1;
    }
    pos
}

/// Emit `OUT_DIR/pinned_ratios.rs`: the table as a const lookup.
fn emit_pinned_ratios() {
    let manifest = env::var("CARGO_MANIFEST_DIR").expect("CARGO_MANIFEST_DIR");
    let path = PathBuf::from(&manifest).join("docs/ic/calibration.json");
    let text =
        std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("reading {}: {e}", path.display()));
    let bytes = text.as_bytes();

    // Locate the "instances" object.
    let mut pos = 0usize;
    let instances_at = loop {
        let rel = match text[pos..].find("\"instances\"") {
            Some(r) => r,
            None => panic!("{}: no \"instances\" object", path.display()),
        };
        let here = pos + rel;
        let after = skip_ws(&text, here + "\"instances\"".len());
        if bytes.get(after) == Some(&b':') {
            let brace = skip_ws(&text, after + 1);
            if bytes.get(brace) == Some(&b'{') {
                break brace + 1;
            }
        }
        pos = here + 1;
    };

    let mut rows: Vec<(String, Vec<(String, f64)>)> = Vec::new();
    let mut pos = instances_at;
    loop {
        pos = skip_ws(&text, pos);
        match bytes.get(pos) {
            Some(b'}') => break,
            Some(b',') => {
                pos += 1;
                continue;
            }
            _ => {}
        }
        // Instance key.
        let (key, mut p) = json_string(&text, pos)
            .unwrap_or_else(|| panic!("{}: malformed instance key at {pos}", path.display()));
        p = skip_ws(&text, p);
        if bytes.get(p) != Some(&b':') {
            panic!("{}: instance {key}: expected ':'", path.display());
        }
        p = skip_ws(&text, p + 1);
        if bytes.get(p) != Some(&b'{') {
            panic!("{}: instance {key}: expected '{{'", path.display());
        }
        p += 1;
        // Row entries.
        let mut entries: Vec<(String, f64)> = Vec::new();
        loop {
            p = skip_ws(&text, p);
            match bytes.get(p) {
                Some(b'}') => {
                    p += 1;
                    break;
                }
                Some(b',') => {
                    p += 1;
                    continue;
                }
                _ => {}
            }
            let (unit, mut q) = json_string(&text, p)
                .unwrap_or_else(|| panic!("{}: instance {key}: malformed unit name", path.display()));
            q = skip_ws(&text, q);
            if bytes.get(q) != Some(&b':') {
                panic!("{}: instance {key}, unit {unit}: expected ':'", path.display());
            }
            q = skip_ws(&text, q + 1);
            let start = q;
            while let Some(&b) = bytes.get(q) {
                if b.is_ascii_digit() || matches!(b, b'-' | b'+' | b'.' | b'e' | b'E') {
                    q += 1;
                } else {
                    break;
                }
            }
            let num = text
                .get(start..q)
                .unwrap_or("")
                .parse::<f64>()
                .unwrap_or_else(|_| panic!("{}: instance {key}, unit {unit}: bad number", path.display()));
            entries.push((unit, num));
            p = q;
        }
        rows.push((key, entries));
        pos = p;
    }

    let out = PathBuf::from(env::var("OUT_DIR").expect("OUT_DIR"));
    let dest = out.join("pinned_ratios.rs");
    let mut code = String::from(
        "// Generated by build.rs from docs/ic/calibration.json - do not edit.\n\
         // Increment 63: the compile-time replacement for the runtime parse of\n\
         // the embedded document.\n\
         pub static PINNED_RATIOS: &[(&str, &[(&str, f64)])] = &[\n",
    );
    for (key, entries) in &rows {
        use std::fmt::Write;
        let _ = write!(code, "    ({:?}, &[\n", key);
        for (unit, v) in entries {
            let _ = write!(code, "        ({:?}, {:?}),\n", unit, v);
        }
        let _ = write!(code, "    ]),\n");
    }
    code.push_str("];\n");
    std::fs::write(&dest, code)
        .unwrap_or_else(|e| panic!("writing {}: {e}", dest.display()));
}
