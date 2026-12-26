fn main() {
    cc::Build::new().cpp(true).file("csrc/fplll_shim.cpp").flag_if_supported("-std=c++11").compile("fplll_shim");
    let dir = std::env::var("FPLLL_LIB_DIR").ok();
    if let Some(d) = dir { println!("cargo:rustc-link-search=native={d}"); }
    println!("cargo:rustc-link-lib=dylib=fplll");
    println!("cargo:rustc-link-lib=dylib=mpfr");
    println!("cargo:rustc-link-lib=dylib=gmp");
    println!("cargo:rerun-if-changed=csrc/fplll_shim.cpp");
}
