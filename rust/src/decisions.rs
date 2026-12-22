//! The `decisions.json` sidecar every tool writes next to its store (cellStudio reads it).
//!
//! `<store stem>.<tool>.decisions.json`, e.g. `04_graph.cellNeighbors.decisions.json`. Schema 1:
//! `resolved` holds only the values that were `auto` on the command line, keyed by the workflow
//! field name (`src/cellTools/workflow/schema.py`); `rules` says in one line how each was derived;
//! `counts` and `warnings` are for display; `diagnostics` is small per-tool data (big arrays go to
//! TSV or the store).

use anyhow::{Context, Result};
use serde_json::{json, Map, Value};
use std::path::{Path, PathBuf};

pub const SCHEMA: u32 = 1;

pub struct Decisions {
    tool: String,
    phase: String,
    resolved: Map<String, Value>,
    rules: Map<String, Value>,
    counts: Map<String, Value>,
    warnings: Vec<String>,
    diagnostics: Map<String, Value>,
}

impl Decisions {
    /// `tool` is the user-facing command (`cellQC-rna`), `phase` the workflow phase it serves.
    pub fn new(tool: &str, phase: &str) -> Self {
        Self {
            tool: tool.into(),
            phase: phase.into(),
            resolved: Map::new(),
            rules: Map::new(),
            counts: Map::new(),
            warnings: vec![],
            diagnostics: Map::new(),
        }
    }

    /// An `auto` that became `value`; `field` is the workflow field name, `rule` one line of how.
    pub fn resolve(&mut self, field: &str, value: impl Into<Value>, rule: &str) {
        self.resolved.insert(field.into(), value.into());
        self.rules.insert(field.into(), Value::String(rule.into()));
    }

    pub fn count(&mut self, key: &str, value: impl Into<Value>) {
        self.counts.insert(key.into(), value.into());
    }

    pub fn warn(&mut self, msg: impl Into<String>) {
        self.warnings.push(msg.into());
    }

    pub fn diagnostic(&mut self, key: &str, value: impl Into<Value>) {
        self.diagnostics.insert(key.into(), value.into());
    }

    pub fn to_json(&self) -> Value {
        json!({
            "schema": SCHEMA,
            "tool": self.tool,
            "version": env!("CARGO_PKG_VERSION"),
            "phase": self.phase,
            "resolved": self.resolved,
            "rules": self.rules,
            "counts": self.counts,
            "warnings": self.warnings,
            "diagnostics": self.diagnostics,
        })
    }

    /// Write the sidecar for `store`; returns its path.
    pub fn write(&self, store: &Path) -> Result<PathBuf> {
        let path = sidecar_path(store, &self.tool);
        let text = serde_json::to_string_pretty(&self.to_json())? + "\n";
        std::fs::write(&path, text).with_context(|| format!("write {}", path.display()))?;
        Ok(path)
    }
}

/// `<store stem>.<tool>.decisions.json` beside the store (a trailing `.zarr` is the extension).
pub fn sidecar_path(store: &Path, tool: &str) -> PathBuf {
    let name = store.file_name().map(|s| s.to_string_lossy().into_owned()).unwrap_or_default();
    let stem = name.strip_suffix(".zarr").unwrap_or(&name);
    store.with_file_name(format!("{stem}.{tool}.decisions.json"))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sidecar_sits_beside_the_store() {
        let p = sidecar_path(Path::new("/o/04_graph.zarr"), "cellNeighbors");
        assert_eq!(p, PathBuf::from("/o/04_graph.cellNeighbors.decisions.json"));
        assert_eq!(
            sidecar_path(Path::new("x/store"), "cellRNA"),
            PathBuf::from("x/store.cellRNA.decisions.json")
        );
    }

    #[test]
    fn json_has_the_documented_keys_and_round_trips() {
        let mut d = Decisions::new("cellQC-rna", "qc");
        d.resolve("min_genes", 851.6, "MAD lower bound");
        d.count("cells_in", 7022);
        d.warn("no gene matches --mt-prefix 'MT-'");
        d.diagnostic("k", 15);
        let dir = std::env::temp_dir().join(format!("decisions-test-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = d.write(&dir.join("01_qc.zarr")).unwrap();
        let v: Value = serde_json::from_slice(&std::fs::read(&path).unwrap()).unwrap();
        assert_eq!(v["schema"], 1);
        assert_eq!(v["phase"], "qc");
        assert_eq!(v["resolved"]["min_genes"], 851.6);
        assert_eq!(v["rules"]["min_genes"], "MAD lower bound");
        assert_eq!(v["counts"]["cells_in"], 7022);
        assert_eq!(v["warnings"][0], "no gene matches --mt-prefix 'MT-'");
        assert_eq!(v["diagnostics"]["k"], 15);
        std::fs::remove_dir_all(dir).ok();
    }
}
