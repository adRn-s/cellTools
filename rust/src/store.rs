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
