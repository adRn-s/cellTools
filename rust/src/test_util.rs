//! Test-only helpers shared by the binaries' unit tests (each binary declares `#[cfg(test)] mod test_util;`).
#![allow(dead_code)]

use std::io::Write;
use std::path::PathBuf;

/// Fresh empty directory under `$TMPDIR`, unique per process and tag.
pub fn tmpdir(tag: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("celltools_ut_{}_{tag}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

pub fn write_text(path: &PathBuf, body: &str) {
    std::fs::write(path, body).unwrap();
}

/// Plain gzip file.
pub fn write_gz(path: &PathBuf, body: &str) {
    let mut e = flate2::write::GzEncoder::new(std::fs::File::create(path).unwrap(), flate2::Compression::fast());
    e.write_all(body.as_bytes()).unwrap();
    e.finish().unwrap();
}

/// bgzip + tabix (BED preset) fragments file. `lines` must be sorted by chrom then start.
pub fn write_fragments(path: &PathBuf, lines: &[&str]) {
    let mut w = rust_htslib::bgzf::Writer::from_path(path).unwrap();
    for l in lines {
        w.write_all(l.as_bytes()).unwrap();
        w.write_all(b"\n").unwrap();
    }
    drop(w);
    let c = std::ffi::CString::new(path.to_str().unwrap()).unwrap();
    let ret = unsafe { rust_htslib::htslib::tbx_index_build(c.as_ptr(), -1, &rust_htslib::htslib::tbx_conf_bed) };
    assert_eq!(ret, 0, "tabix index build failed");
}
