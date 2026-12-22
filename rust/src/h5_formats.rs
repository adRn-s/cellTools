//! anndata `.h5ad` (on-disk encoding) and loom readers. Both return cells × genes counts.
//!
//! h5ad count source, first match wins: `X` when its values are all non-negative integers, then
//! `layers/counts`, then `raw/X` (with `raw/var` names). Float data is never normalised here: when
//! no source holds integers the read fails.

use crate::h5::{read_strings, TenxMatrix};
use crate::matrix_io::{csc_to_csr, csr_sorted, dense_counts, is_count_sample, to_count};
use anyhow::{bail, Context, Result};
use hdf5::types::VarLenUnicode;
use hdf5::{File, Group};
use nalgebra_sparse::csr::CsrMatrix;


fn str_attr(loc: &Group, name: &str) -> Result<String> {
    let v: VarLenUnicode = loc.attr(name)?.read_scalar()?;
    Ok(v.as_str().to_string())
}

fn exists(f: &File, path: &str) -> bool {
    f.dataset(path).is_ok() || f.group(path).is_ok()
}

/// Names from a frame group (`obs`, `var`, `raw/var`): the dataset named by its `_index` attribute.
fn index_names(f: &File, frame: &str) -> Result<Vec<String>> {
    let g = f.group(frame)?;
    let idx = str_attr(&g, "_index")?;
    read_strings(&g.dataset(&idx)?)
}

/// Values of a string `var` column: a plain string dataset, or an anndata categorical group
/// (`categories` + `codes`). A missing code (-1) takes the index name of that row. `None` when absent.
fn string_column(g: &Group, col: &str, index: &[String]) -> Result<Option<Vec<String>>> {
    if let Ok(ds) = g.dataset(col) {
        return read_strings(&ds).map(Some);
    }
    let Ok(cat) = g.group(col) else { return Ok(None) };
    let cats = read_strings(&cat.dataset("categories")?)?;
    let codes: Vec<i64> = cat.dataset("codes")?.read_raw()?;
    anyhow::ensure!(codes.len() == index.len(), "{col}: {} codes for {} rows", codes.len(), index.len());
    codes
        .iter()
        .zip(index)
        .map(|(&c, id)| match c {
            -1 => Ok(id.clone()),
            c => cats.get(usize::try_from(c)?).cloned().with_context(|| format!("{col}: code {c} >= {} categories", cats.len())),
        })
        .collect::<Result<Vec<String>>>()
        .map(Some)
}

/// Names, gene IDs and feature types of a `var` frame. Names come from `feature_name` when present
/// (the index then holds IDs), else the index. IDs come from `gene_ids` or `feature_id`, else the index.
/// Feature type defaults to Gene Expression.
fn var_columns(f: &File, frame: &str) -> Result<(Vec<String>, Vec<String>, Vec<String>)> {
    let g = f.group(frame)?;
    let index = index_names(f, frame)?;
    let names = string_column(&g, "feature_name", &index)?.unwrap_or_else(|| index.clone());
    let ids = match ["gene_ids", "feature_id"].into_iter().find(|c| g.dataset(c).is_ok()) {
        Some(c) => read_strings(&g.dataset(c)?)?,
        None => index,
    };
    let types = if g.dataset("feature_types").is_ok() {
        read_strings(&g.dataset("feature_types")?)?
    } else {
        vec!["Gene Expression".to_string(); names.len()]
    };
    Ok((names, ids, types))
}

/// Counts at `path` (dense dataset or sparse group) as cells × genes, or `None` when the sampled
/// values are not all integers. Non-integer values found later in a full read are an error.
fn read_counts(f: &File, path: &str) -> Result<Option<CsrMatrix<u32>>> {
    if let Ok(ds) = f.dataset(path) {
        let shape = ds.shape();
        anyhow::ensure!(shape.len() == 2, "{path}: X must be 2-D, got {shape:?}");
        let vals: Vec<f64> = ds.read_raw()?;
        if !is_count_sample(&vals) {
            return Ok(None);
        }
        return dense_counts(shape[0], shape[1], &vals, false, path).map(Some);
    }
    let g = f.group(path)?;
    let enc = str_attr(&g, "encoding-type")?;
    let shape: Vec<i64> = g.attr("shape")?.read_raw()?;
    let (nr, nc) = (usize::try_from(shape[0])?, usize::try_from(shape[1])?);
    let data: Vec<f64> = g.dataset("data")?.read_raw()?;
    if !is_count_sample(&data) {
        return Ok(None);
    }
    let vals = data.iter().map(|&v| to_count(v, path)).collect::<Result<Vec<u32>>>()?;
    let to_usize = |v: Vec<i64>| v.into_iter().map(usize::try_from).collect::<std::result::Result<Vec<usize>, _>>();
    let indices = to_usize(g.dataset("indices")?.read_raw()?)?;
    let indptr = to_usize(g.dataset("indptr")?.read_raw()?)?;
    let m = match enc.as_str() {
        "csr_matrix" => csr_sorted(nr, nc, indptr, indices, vals, path)?,
        "csc_matrix" => csc_to_csr(nr, nc, &indptr, &indices, &vals, path)?,
        other => bail!("{path}: unsupported encoding-type {other:?}"),
    };
    Ok(Some(m))
}

pub fn read_h5ad(f: &File) -> Result<TenxMatrix> {
    let barcodes = index_names(f, "obs")?;
    for (matrix, frame) in [("X", "var"), ("layers/counts", "var"), ("raw/X", "raw/var")] {
        if !exists(f, matrix) {
            continue;
        }
        let Some(counts) = read_counts(f, matrix)? else { continue };
        let (gene_names, gene_ids, feature_types) = var_columns(f, frame)?;
        anyhow::ensure!(
            counts.nrows() == barcodes.len() && counts.ncols() == gene_names.len(),
            "{matrix}: shape {}x{} does not match obs ({}) x {frame} ({})",
            counts.nrows(),
            counts.ncols(),
            barcodes.len(),
            gene_names.len()
        );
        return Ok(TenxMatrix { counts, barcodes, gene_ids, gene_names, feature_types });
    }
    bail!("no raw counts: X is not integer-valued and no layers/counts or raw/X counts found")
}

/// loom: `matrix` is dense genes × cells; `row_attrs/Gene` (else `Accession`) names the genes,
/// `row_attrs/Accession` gives gene IDs when present, `col_attrs/CellID` the cells.
pub fn read_loom(f: &File) -> Result<TenxMatrix> {
    let ds = f.dataset("matrix")?;
    let shape = ds.shape();
    anyhow::ensure!(shape.len() == 2, "loom matrix must be 2-D, got {shape:?}");
    let vals: Vec<f64> = ds.read_raw()?;
    let first = |paths: &[&str]| -> Result<Vec<String>> {
        let p = paths.iter().find(|p| f.dataset(p).is_ok()).with_context(|| format!("loom: none of {paths:?}"))?;
        read_strings(&f.dataset(p)?)
    };
    let gene_names = first(&["row_attrs/Gene", "row_attrs/Accession"])?;
    let gene_ids = if f.dataset("row_attrs/Accession").is_ok() { first(&["row_attrs/Accession"])? } else { gene_names.clone() };
    let barcodes = first(&["col_attrs/CellID"])?;
    let counts = dense_counts(shape[0], shape[1], &vals, true, "loom")?;
    anyhow::ensure!(
        counts.nrows() == barcodes.len() && counts.ncols() == gene_names.len(),
        "loom: matrix {}x{} vs {} cells and {} genes",
        shape[1],
        shape[0],
        barcodes.len(),
        gene_names.len()
    );
    let feature_types = vec!["Gene Expression".to_string(); gene_names.len()];
    Ok(TenxMatrix { counts, barcodes, gene_ids, gene_names, feature_types })
}

#[cfg(test)]
mod tests {
    use super::*;
    use hdf5::types::VarLenUnicode as Vl;
    use std::path::{Path, PathBuf};
    use std::str::FromStr;

    fn vlen(v: &[&str]) -> Vec<Vl> {
        v.iter().map(|s| Vl::from_str(s).unwrap()).collect()
    }

    fn set_str_attr(loc: &Group, name: &str, value: &str) {
        loc.new_attr::<Vl>().create(name).unwrap().write_scalar(&Vl::from_str(value).unwrap()).unwrap();
    }

    fn tmp(tag: &str) -> (PathBuf, PathBuf) {
        let dir = std::env::temp_dir().join(format!("h5fmt_{}_{tag}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("t.h5ad");
        (dir, path)
    }

    /// 3 cells × 4 genes h5ad with `var` indexed by `ids`; `extra` adds `var` columns.
    fn write_h5ad(path: &Path, ids: &[&str], extra: impl FnOnce(&Group)) {
        let f = hdf5::File::create(path).unwrap();
        let obs = f.create_group("obs").unwrap();
        set_str_attr(&obs, "_index", "_index");
        obs.new_dataset_builder().with_data(&vlen(&["AAAC-1", "CCCG-1", "GGGT-1"])).create("_index").unwrap();
        let var = f.create_group("var").unwrap();
        set_str_attr(&var, "_index", "_index");
        var.new_dataset_builder().with_data(&vlen(ids)).create("_index").unwrap();
        extra(&var);
        f.new_dataset::<f64>().shape((3, 4)).create("X").unwrap().write_raw(&[1., 0., 2., 0., 0., 3., 0., 4., 5., 0., 0., 6.]).unwrap();
    }

    /// anndata categorical column: `categories` plus `codes` (-1 = missing).
    fn categorical(var: &Group, col: &str, cats: &[&str], codes: &[i16]) {
        let g = var.create_group(col).unwrap();
        set_str_attr(&g, "encoding-type", "categorical");
        g.new_dataset_builder().with_data(&vlen(cats)).create("categories").unwrap();
        g.new_dataset_builder().with_data(codes).create("codes").unwrap();
    }

    #[test]
    fn categorical_feature_name_is_gene_name_and_index_is_gene_id() {
        let (dir, path) = tmp("cat");
        write_h5ad(&path, &["ENSMUSG1", "ENSMUSG2", "ENSMUSG3", "ENSMUSG4"], |var| {
            // Gene 2 has no symbol (-1) and falls back to its index name. Gene 3 repeats gene 0's symbol.
            categorical(var, "feature_name", &["mt-Co1", "Actb"], &[0, 1, -1, 0]);
        });
        let m = read_h5ad(&hdf5::File::open(&path).unwrap()).unwrap();
        assert_eq!(m.gene_names, vec!["mt-Co1", "Actb", "ENSMUSG3", "mt-Co1"]);
        assert_eq!(m.gene_ids, vec!["ENSMUSG1", "ENSMUSG2", "ENSMUSG3", "ENSMUSG4"]);
        std::fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn plain_string_feature_name_is_gene_name() {
        let (dir, path) = tmp("plain");
        write_h5ad(&path, &["ENSMUSG1", "ENSMUSG2", "ENSMUSG3", "ENSMUSG4"], |var| {
            var.new_dataset_builder().with_data(&vlen(&["mt-Co1", "Actb", "mt-Nd1", "Gapdh"])).create("feature_name").unwrap();
        });
        let m = read_h5ad(&hdf5::File::open(&path).unwrap()).unwrap();
        assert_eq!(m.gene_names, vec!["mt-Co1", "Actb", "mt-Nd1", "Gapdh"]);
        assert_eq!(m.gene_ids, vec!["ENSMUSG1", "ENSMUSG2", "ENSMUSG3", "ENSMUSG4"]);
        std::fs::remove_dir_all(&dir).ok();
    }

    /// Without `feature_name` the index stays the name (10x-style h5ad), `gene_ids` stays the ID.
    #[test]
    fn without_feature_name_index_is_name() {
        let (dir, path) = tmp("none");
        write_h5ad(&path, &["Actb", "mt-Co1", "Gapdh", "mt-Nd1"], |var| {
            var.new_dataset_builder().with_data(&vlen(&["ENSMUSG1", "ENSMUSG2", "ENSMUSG3", "ENSMUSG4"])).create("gene_ids").unwrap();
        });
        let m = read_h5ad(&hdf5::File::open(&path).unwrap()).unwrap();
        assert_eq!(m.gene_names, vec!["Actb", "mt-Co1", "Gapdh", "mt-Nd1"]);
        assert_eq!(m.gene_ids, vec!["ENSMUSG1", "ENSMUSG2", "ENSMUSG3", "ENSMUSG4"]);
        std::fs::remove_dir_all(&dir).ok();
    }
}
