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
