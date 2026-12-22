//! Output-path guard shared by the binaries that write Zarr (AnnData) stores.

use anyhow::{bail, Result};
use std::path::Path;

/// Prepare `path` for a fresh Zarr store.
///
/// Absent path: Ok. Directory holding `zarr.json` or `.zgroup`: removed, Ok.
/// Anything else: Err, nothing is touched.
pub fn prepare_output(path: &Path) -> Result<()> {
    if !path.exists() {
        return Ok(());
    }
    if path.is_dir() && (path.join("zarr.json").exists() || path.join(".zgroup").exists()) {
        std::fs::remove_dir_all(path)?;
        return Ok(());
    }
    bail!(
        "refusing to overwrite non-Zarr path {}: remove it yourself or choose another output",
        path.display()
    )
}

/// Drop the inline `consolidated_metadata` from the root `zarr.json` of the store at `path`.
///
/// anndata-zarr adds arrays and groups (obsp, obsm, ...) without refreshing that block, and zarr 3
/// readers (anndata.read_zarr) trust it, so new keys look absent. Without the block readers walk
/// the store. Call after the AnnData handle is closed or dropped. No-op for stores without it.
pub fn drop_consolidated(path: &Path) -> Result<()> {
    let root = path.join("zarr.json");
    let mut v: serde_json::Value = serde_json::from_slice(&std::fs::read(&root)?)?;
    if v.as_object_mut().and_then(|o| o.remove("consolidated_metadata")).is_some() {
        std::fs::write(&root, serde_json::to_vec(&v)?)?;
    }
    Ok(())
}
