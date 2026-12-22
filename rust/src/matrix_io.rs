//! Reads a cells × genes count matrix from any supported input. `read_matrix` picks the format by
//! sniffing: a directory is an MTX directory; a file with the HDF5 signature is inspected for its
//! layout (10x v3, Cell Ranger v2, h5ad, loom); other files are picked by extension
//! (`.mtx[.gz]`, dense `.csv/.tsv/.txt[.gz]`).
//!
//! Dense text tables: first column = row names, first line = column names. Rows are genes and
//! columns are cells, unless the top-left header cell is `cell`, `cells`, `barcode`, `barcodes`
//! or `cell_id` (case-insensitive), then rows are cells.
//!
//! Count formats accept only non-negative integer values; anything else is an error.

use crate::h5::{open, read_10x_h5, read_10x_v2_h5, TenxMatrix};
use crate::h5_formats::{read_h5ad, read_loom};
use anyhow::{bail, Context, Result};
use flate2::read::GzDecoder;
use nalgebra_sparse::csr::CsrMatrix;
use std::fs::File;
use std::io::{BufRead, BufReader, Read};
use std::path::{Path, PathBuf};

const SUPPORTED: &str = "supported inputs: a 10x v3 .h5 (matrix/); a Cell Ranger v2 .h5 (<genome>/); \
an .h5ad (X, obs, var); a loom .loom (matrix, row_attrs, col_attrs); an MTX directory or matrix.mtx[.gz] \
with barcodes.tsv[.gz] and features.tsv[.gz] (or genes.tsv[.gz]); a dense .csv/.tsv/.txt[.gz] table";

const HDF5_SIGNATURE: [u8; 8] = [0x89, b'H', b'D', b'F', 0x0d, 0x0a, 0x1a, 0x0a];

/// Values inspected by `is_count_sample` before a full integer check.
const SAMPLE: usize = 10_000;

pub fn read_matrix(path: &Path) -> Result<TenxMatrix> {
    if path.is_dir() {
        let mtx = find_file(path, &["matrix.mtx".into()]).with_context(|| format!("no matrix.mtx[.gz] in {}", path.display()))?;
        return read_mtx(&mtx, "");
    }
    if is_hdf5(path) {
        return read_hdf5(path);
    }
    let name = path.file_name().and_then(|n| n.to_str()).unwrap_or_default().to_ascii_lowercase();
    if let Some(stem) = name.strip_suffix(".mtx.gz").or_else(|| name.strip_suffix(".mtx")) {
        // `<sample>_matrix.mtx` has siblings `<sample>_barcodes.tsv` and `<sample>_features.tsv`.
        let prefix = stem.strip_suffix("matrix").unwrap_or("");
        return read_mtx(path, prefix);
    }
    let base = name.strip_suffix(".gz").unwrap_or(&name);
    if base.ends_with(".csv") || base.ends_with(".tsv") || base.ends_with(".txt") {
        return read_dense(path, base.ends_with(".csv"));
    }
    bail!("{}: unrecognised count matrix format. {SUPPORTED}", path.display())
}

fn is_hdf5(path: &Path) -> bool {
    let mut sig = [0u8; 8];
    File::open(path).and_then(|mut f| f.read_exact(&mut sig)).is_ok() && sig == HDF5_SIGNATURE
}

fn read_hdf5(path: &Path) -> Result<TenxMatrix> {
    let f = open(path)?;
    let members = f.member_names()?;
    let has = |n: &str| members.iter().any(|m| m == n);
    if has("X") && has("obs") && has("var") {
        return read_h5ad(&f).with_context(|| path.display().to_string());
    }
    if has("matrix") {
        if f.group("matrix").is_ok() {
            return read_10x_h5(path);
        }
        if has("row_attrs") && has("col_attrs") {
            return read_loom(&f).with_context(|| path.display().to_string());
        }
    }
    for m in &members {
        if let Ok(g) = f.group(m) {
            if g.dataset("data").is_ok() && g.dataset("indices").is_ok() && g.dataset("barcodes").is_ok() {
                return read_10x_v2_h5(path, m);
            }
        }
    }
    bail!("{}: HDF5 file with no known count matrix layout. {SUPPORTED}", path.display())
}

/// Opens a text file, gunzipping when the name ends in `.gz`.
fn open_text(path: &Path) -> Result<Box<dyn BufRead>> {
    let f = File::open(path).with_context(|| format!("open {}", path.display()))?;
    if path.extension().is_some_and(|e| e == "gz") {
        Ok(Box::new(BufReader::new(GzDecoder::new(f))))
    } else {
        Ok(Box::new(BufReader::new(f)))
    }
}

/// First existing `dir/stem` or `dir/stem.gz`.
fn find_file(dir: &Path, stems: &[String]) -> Option<PathBuf> {
    stems.iter().flat_map(|s| [dir.join(s), dir.join(format!("{s}.gz"))]).find(|p| p.is_file())
}

/// MatrixMarket coordinate matrix with 10x-style sibling files `<prefix>barcodes.tsv[.gz]` and
/// `<prefix>features.tsv[.gz]` (or `genes.tsv[.gz]`) in the directory of `mtx`. `prefix` is the
/// sibling file-name prefix (`""` for a directory or plain `matrix.mtx`).
fn read_mtx(mtx: &Path, prefix: &str) -> Result<TenxMatrix> {
    let dir = mtx.parent().unwrap_or(Path::new("."));
    let bc_path = find_file(dir, &[format!("{prefix}barcodes.tsv")])
        .with_context(|| format!("no {prefix}barcodes.tsv[.gz] in {}", dir.display()))?;
    let feat_path = find_file(dir, &[format!("{prefix}features.tsv"), format!("{prefix}genes.tsv")])
        .with_context(|| format!("no {prefix}features.tsv[.gz] or genes.tsv[.gz] in {}", dir.display()))?;

    let barcodes: Vec<String> = open_text(&bc_path)?
        .lines()
        .map(|l| l.map(|l| l.split('\t').next().unwrap_or_default().trim_end().to_string()))
        .collect::<std::io::Result<_>>()?;
    let mut gene_ids = Vec::new();
    let mut gene_names = Vec::new();
    let mut feature_types = Vec::new();
    for line in open_text(&feat_path)?.lines() {
        let line = line?;
        let cols: Vec<&str> = line.trim_end().split('\t').collect();
        anyhow::ensure!(cols.len() >= 2, "{}: a feature line has {} column(s), need id and name", feat_path.display(), cols.len());
        gene_ids.push(cols[0].to_string());
        gene_names.push(cols[1].to_string());
        feature_types.push(cols.get(2).copied().unwrap_or("Gene Expression").to_string());
    }

    let what = mtx.display().to_string();
    let mut lines = open_text(mtx)?.lines();
    let banner = lines.next().with_context(|| format!("{what}: empty file"))??;
    anyhow::ensure!(
        banner.starts_with("%%MatrixMarket") && banner.contains("coordinate"),
        "{what}: only MatrixMarket coordinate format is supported"
    );
    let dims = loop {
        let line = lines.next().with_context(|| format!("{what}: no size line"))??;
        if !line.starts_with('%') {
            break line;
        }
    };
    let mut d = dims.split_ascii_whitespace().map(|t| t.parse::<usize>());
    let (rows, cols) = match (d.next(), d.next()) {
        (Some(Ok(r)), Some(Ok(c))) => (r, c),
        _ => bail!("{what}: bad size line {dims:?}"),
    };
    let (n_bc, n_feat) = (barcodes.len(), gene_ids.len());
    // 10x writes genes × cells; accept cells × genes when only that shape fits.
    let genes_by_cells = if rows == n_feat && cols == n_bc {
        true
    } else if rows == n_bc && cols == n_feat {
        false
    } else {
        bail!("{what}: matrix {rows}x{cols} fits neither {n_feat} features x {n_bc} barcodes")
    };

    let mut triplets = Vec::new();
    for line in lines {
        let line = line?;
        let mut t = line.split_ascii_whitespace();
        let (Some(r), Some(c), Some(v)) = (t.next(), t.next(), t.next()) else {
            bail!("{what}: entry line {line:?} needs row, col, value");
        };
        let r: usize = r.parse().with_context(|| what.clone())?;
        let c: usize = c.parse().with_context(|| what.clone())?;
        anyhow::ensure!(r >= 1 && r <= rows && c >= 1 && c <= cols, "{what}: entry ({r}, {c}) outside {rows}x{cols}");
        let v = to_count(v.parse::<f64>().with_context(|| what.clone())?, &what)?;
        let (cell, gene) = if genes_by_cells { (c - 1, r - 1) } else { (r - 1, c - 1) };
        triplets.push((cell, gene, v));
    }
    let counts = csr_from_triplets(n_bc, n_feat, triplets, &what)?;
    Ok(TenxMatrix { counts, barcodes, gene_ids, gene_names, feature_types })
}

/// Dense table: `csv` selects comma separators, otherwise tab. Zero cells are skipped while reading.
fn read_dense(path: &Path, csv: bool) -> Result<TenxMatrix> {
    let sep = if csv { ',' } else { '\t' };
    let what = path.display().to_string();
    let mut lines = open_text(path)?.lines();
    let header_line = lines.next().with_context(|| format!("{what}: empty table"))??;
    let header: Vec<&str> = header_line.trim_end().split(sep).collect();
    let rows_are_cells = matches!(
        header[0].trim().to_ascii_lowercase().as_str(),
        "cell" | "cells" | "barcode" | "barcodes" | "cell_id"
    );
    let col_names: Vec<String> = header[1..].iter().map(|s| s.to_string()).collect();
    let mut row_names = Vec::new();
    let mut triplets = Vec::new();
    for line in lines {
        let line = line?;
        let r = row_names.len();
        let mut fields = line.trim_end().split(sep);
        row_names.push(fields.next().unwrap_or_default().to_string());
        let mut n = 0;
        for (c, tok) in fields.enumerate() {
            n += 1;
            let v = tok.trim().parse::<f64>().with_context(|| format!("{what}: row {}: {tok:?}", row_names.len()))?;
            if v != 0.0 {
                anyhow::ensure!(c < col_names.len(), "{what}: row {} has more fields than the header", row_names.len());
                triplets.push((r, c, to_count(v, &what)?));
            }
        }
        anyhow::ensure!(n == col_names.len(), "{what}: row {} has {n} values, header has {}", row_names.len(), col_names.len());
    }
    let (n_rows, n_cols) = (row_names.len(), col_names.len());
    let feature_types = |n| vec!["Gene Expression".to_string(); n];
    if rows_are_cells {
        let counts = csr_from_triplets(n_rows, n_cols, triplets, &what)?;
        Ok(TenxMatrix { counts, barcodes: row_names, gene_ids: col_names.clone(), gene_names: col_names, feature_types: feature_types(n_cols) })
    } else {
        let triplets = triplets.into_iter().map(|(g, c, v)| (c, g, v)).collect();
        let counts = csr_from_triplets(n_cols, n_rows, triplets, &what)?;
        Ok(TenxMatrix { counts, barcodes: col_names, gene_ids: row_names.clone(), gene_names: row_names, feature_types: feature_types(n_rows) })
    }
}

/// Count value, or an error for negative, fractional, non-finite or too large values.
pub(crate) fn to_count(v: f64, what: &str) -> Result<u32> {
    anyhow::ensure!(is_count(v), "{what}: value {v} is not a non-negative integer count");
    Ok(v as u32)
}

fn is_count(v: f64) -> bool {
    v >= 0.0 && v.fract() == 0.0 && v <= u32::MAX as f64
}

/// True when a bounded, evenly strided sample of `vals` are all counts. A false result means the
/// data is not counts; a true result still needs `to_count` on every value.
pub(crate) fn is_count_sample(vals: &[f64]) -> bool {
    let step = (vals.len() / SAMPLE).max(1);
    vals.iter().step_by(step).all(|&v| is_count(v))
}

/// CSR from (row, col, value) triplets. Sorts them; duplicate coordinates are an error.
pub(crate) fn csr_from_triplets(n_rows: usize, n_cols: usize, mut t: Vec<(usize, usize, u32)>, what: &str) -> Result<CsrMatrix<u32>> {
    t.sort_unstable();
    if let Some(w) = t.windows(2).find(|w| w[0].0 == w[1].0 && w[0].1 == w[1].1) {
        bail!("{what}: duplicate entry at ({}, {})", w[0].0, w[0].1);
    }
    let mut offsets = vec![0usize; n_rows + 1];
    for &(r, c, _) in &t {
        anyhow::ensure!(r < n_rows && c < n_cols, "{what}: entry ({r}, {c}) outside {n_rows}x{n_cols}");
        offsets[r + 1] += 1;
    }
    for r in 0..n_rows {
        offsets[r + 1] += offsets[r];
    }
    let cols = t.iter().map(|x| x.1).collect();
    let vals = t.iter().map(|x| x.2).collect();
    CsrMatrix::try_from_csr_data(n_rows, n_cols, offsets, cols, vals).map_err(|e| anyhow::anyhow!("{what}: invalid CSR: {e:?}"))
}

/// Row-major dense `rows × cols` of counts → CSR of cells × genes. `transpose`: rows are genes.
pub(crate) fn dense_counts(rows: usize, cols: usize, vals: &[f64], transpose: bool, what: &str) -> Result<CsrMatrix<u32>> {
    anyhow::ensure!(vals.len() == rows * cols, "{what}: {} values for {rows}x{cols}", vals.len());
    let (n_cells, n_genes) = if transpose { (cols, rows) } else { (rows, cols) };
    let mut offsets = Vec::with_capacity(n_cells + 1);
    offsets.push(0);
    let mut indices = Vec::new();
    let mut values = Vec::new();
    for c in 0..n_cells {
        for g in 0..n_genes {
            let v = if transpose { vals[g * cols + c] } else { vals[c * cols + g] };
            if v != 0.0 {
                indices.push(g);
                values.push(to_count(v, what)?);
            }
        }
        offsets.push(indices.len());
    }
    CsrMatrix::try_from_csr_data(n_cells, n_genes, offsets, indices, values).map_err(|e| anyhow::anyhow!("{what}: invalid CSR: {e:?}"))
}

/// CSR from raw arrays whose column indices may be unsorted within rows (10x and anndata do not
/// guarantee order). Sorts each row in place, only when it is out of order, then validates.
pub(crate) fn csr_sorted(nrows: usize, ncols: usize, indptr: Vec<usize>, mut indices: Vec<usize>, mut vals: Vec<u32>, what: &str) -> Result<CsrMatrix<u32>> {
    for r in 0..nrows {
        let range = indptr[r]..indptr[r + 1];
        if indices[range.clone()].windows(2).any(|w| w[0] >= w[1]) {
            let mut pairs: Vec<(usize, u32)> = indices[range.clone()].iter().copied().zip(vals[range.clone()].iter().copied()).collect();
            pairs.sort_unstable_by_key(|p| p.0);
            for (k, (c, v)) in pairs.into_iter().enumerate() {
                indices[range.start + k] = c;
                vals[range.start + k] = v;
            }
        }
    }
    CsrMatrix::try_from_csr_data(nrows, ncols, indptr, indices, vals).map_err(|e| anyhow::anyhow!("{what}: invalid CSR: {e:?}"))
}

/// CSC (`ncols` columns over `colptr`, row indices `rows`) → CSR of the same `nrows × ncols` matrix.
pub(crate) fn csc_to_csr(nrows: usize, ncols: usize, colptr: &[usize], rows: &[usize], vals: &[u32], what: &str) -> Result<CsrMatrix<u32>> {
    anyhow::ensure!(
        colptr.len() == ncols + 1 && colptr.last() == Some(&rows.len()) && vals.len() == rows.len(),
        "{what}: CSC pointers do not match {ncols} columns and {} entries",
        rows.len()
    );
    anyhow::ensure!(rows.iter().all(|&r| r < nrows), "{what}: CSC row index outside {nrows} rows");
    let mut offsets = vec![0usize; nrows + 1];
    for &r in rows {
        offsets[r + 1] += 1;
    }
    for r in 0..nrows {
        offsets[r + 1] += offsets[r];
    }
    let mut next = offsets.clone();
    let mut cols = vec![0usize; rows.len()];
    let mut out = vec![0u32; rows.len()];
    for c in 0..ncols {
        for p in colptr[c]..colptr[c + 1] {
            let q = next[rows[p]];
            cols[q] = c;
            out[q] = vals[p];
            next[rows[p]] += 1;
        }
    }
    CsrMatrix::try_from_csr_data(nrows, ncols, offsets, cols, out).map_err(|e| anyhow::anyhow!("{what}: invalid CSR: {e:?}"))
}

#[cfg(test)]
mod tests {
    use super::*;
    use hdf5::types::VarLenUnicode;
    use std::io::Write;
    use std::str::FromStr;

    /// Shared fixture, cells × genes (3 × 4):
    ///   cell0: G0=1, G2=2
    ///   cell1: G1=3, G3=4
    ///   cell2: G0=5, G3=6
    const BARCODES: [&str; 3] = ["AAAC-1", "CCCG-1", "GGTT-1"];
    const GENES: [&str; 4] = ["G0", "G1", "G2", "G3"];
    const IDS: [&str; 4] = ["ENSG0", "ENSG1", "ENSG2", "ENSG3"];
    const DENSE: [[u32; 4]; 3] = [[1, 0, 2, 0], [0, 3, 0, 4], [5, 0, 0, 6]];

    fn tmp(name: &str) -> PathBuf {
        let d = std::env::temp_dir().join(format!("matrix_io_{}_{name}", std::process::id()));
        std::fs::create_dir_all(&d).unwrap();
        d
    }

    fn vlen(v: &[&str]) -> Vec<VarLenUnicode> {
        v.iter().map(|s| VarLenUnicode::from_str(s).unwrap()).collect()
    }

    fn str_attr(loc: &hdf5::Group, name: &str, value: &str) {
        loc.new_attr::<VarLenUnicode>().create(name).unwrap().write_scalar(&VarLenUnicode::from_str(value).unwrap()).unwrap();
    }

    /// obs/var with `_index` names, plus gene_ids and feature_types columns on var.
    fn write_h5ad_frame(f: &hdf5::File) {
        let obs = f.create_group("obs").unwrap();
        str_attr(&obs, "_index", "_index");
        obs.new_dataset_builder().with_data(&vlen(&BARCODES)).create("_index").unwrap();
        let var = f.create_group("var").unwrap();
        str_attr(&var, "_index", "_index");
        var.new_dataset_builder().with_data(&vlen(&GENES)).create("_index").unwrap();
        var.new_dataset_builder().with_data(&vlen(&IDS)).create("gene_ids").unwrap();
        var.new_dataset_builder().with_data(&vlen(&["Gene Expression"; 4])).create("feature_types").unwrap();
    }

    /// Sparse anndata matrix group, 3 × 4. `indices` may be int32 to exercise HDF5 conversion.
    fn write_sparse<T: hdf5::H5Type>(f: &hdf5::File, group: &str, enc: &str, data: &[f64], indices: &[T], indptr: &[i64]) {
        let g = f.create_group(group).unwrap();
        str_attr(&g, "encoding-type", enc);
        g.new_attr_builder().with_data(&[3i64, 4]).create("shape").unwrap();
        g.new_dataset_builder().with_data(data).create("data").unwrap();
        g.new_dataset_builder().with_data(indices).create("indices").unwrap();
        g.new_dataset_builder().with_data(indptr).create("indptr").unwrap();
    }

    fn write_h5ad_csr(path: &Path) {
        let f = hdf5::File::create(path).unwrap();
        write_h5ad_frame(&f);
        write_sparse(&f, "X", "csr_matrix", &[1., 2., 3., 4., 5., 6.], &[0i32, 2, 1, 3, 0, 3], &[0, 2, 4, 6]);
    }

    /// Same as `write_h5ad_csr` with column indices reversed inside each row (anndata does not sort).
    fn write_h5ad_csr_unsorted(path: &Path) {
        let f = hdf5::File::create(path).unwrap();
        write_h5ad_frame(&f);
        write_sparse(&f, "X", "csr_matrix", &[2., 1., 4., 3., 6., 5.], &[2i32, 0, 3, 1, 3, 0], &[0, 2, 4, 6]);
    }

    fn write_h5ad_csc(path: &Path) {
        let f = hdf5::File::create(path).unwrap();
        write_h5ad_frame(&f);
        // CSC, columns are genes: G0: c0=1, c2=5; G1: c1=3; G2: c0=2; G3: c1=4, c2=6.
        write_sparse(&f, "X", "csc_matrix", &[1., 5., 3., 2., 4., 6.], &[0i64, 2, 1, 0, 1, 2], &[0, 2, 3, 4, 6]);
    }

    fn write_h5ad_dense(path: &Path) {
        let f = hdf5::File::create(path).unwrap();
        write_h5ad_frame(&f);
        let flat: Vec<f64> = DENSE.iter().flatten().map(|&v| v as f64).collect();
        let x = f.new_dataset::<f64>().shape((3, 4)).create("X").unwrap();
        x.write_raw(&flat).unwrap();
        x.new_attr::<VarLenUnicode>().create("encoding-type").unwrap().write_scalar(&VarLenUnicode::from_str("array").unwrap()).unwrap();
    }

    /// Float X (normalised) with the integer counts in layers/counts (CSR).
    fn write_h5ad_layers(path: &Path) {
        let f = hdf5::File::create(path).unwrap();
        write_h5ad_frame(&f);
        let normalised: Vec<f64> = [1., 2., 3., 4., 5., 6.].iter().map(|v| v / 2.5 + 0.1).collect();
        write_sparse(&f, "X", "csr_matrix", &normalised, &[0i64, 2, 1, 3, 0, 3], &[0, 2, 4, 6]);
        let counts = f.create_group("layers").unwrap().create_group("counts").unwrap();
        str_attr(&counts, "encoding-type", "csr_matrix");
        counts.new_attr_builder().with_data(&[3i64, 4]).create("shape").unwrap();
        counts.new_dataset_builder().with_data(&[1i64, 2, 3, 4, 5, 6]).create("data").unwrap();
        counts.new_dataset_builder().with_data(&[0i64, 2, 1, 3, 0, 3]).create("indices").unwrap();
        counts.new_dataset_builder().with_data(&[0i64, 2, 4, 6]).create("indptr").unwrap();
    }

    fn write_v2_h5(path: &Path) {
        let f = hdf5::File::create(path).unwrap();
        let g = f.create_group("GRCh38").unwrap();
        g.new_dataset_builder().with_data(&[4i32, 3]).create("shape").unwrap();
        // CSC genes × cells: cell0: G0=1, G2=2; cell1: G1=3, G3=4; cell2: G0=5, G3=6.
        g.new_dataset_builder().with_data(&[1i32, 2, 3, 4, 5, 6]).create("data").unwrap();
        g.new_dataset_builder().with_data(&[0i64, 2, 1, 3, 0, 3]).create("indices").unwrap();
        g.new_dataset_builder().with_data(&[0i64, 2, 4, 6]).create("indptr").unwrap();
        g.new_dataset_builder().with_data(&vlen(&BARCODES)).create("barcodes").unwrap();
        g.new_dataset_builder().with_data(&vlen(&IDS)).create("genes").unwrap();
        g.new_dataset_builder().with_data(&vlen(&GENES)).create("gene_names").unwrap();
    }

    fn write_loom(path: &Path) {
        let f = hdf5::File::create(path).unwrap();
        // genes × cells, dense
        let mut flat = vec![0f64; 12];
        for (c, row) in DENSE.iter().enumerate() {
            for (g, &v) in row.iter().enumerate() {
                flat[g * 3 + c] = v as f64;
            }
        }
        f.new_dataset::<f64>().shape((4, 3)).create("matrix").unwrap().write_raw(&flat).unwrap();
        let row = f.create_group("row_attrs").unwrap();
        row.new_dataset_builder().with_data(&vlen(&GENES)).create("Gene").unwrap();
        row.new_dataset_builder().with_data(&vlen(&IDS)).create("Accession").unwrap();
        let col = f.create_group("col_attrs").unwrap();
        col.new_dataset_builder().with_data(&vlen(&BARCODES)).create("CellID").unwrap();
    }

    fn gz_write(path: &Path, text: &str) {
        let mut enc = flate2::write::GzEncoder::new(File::create(path).unwrap(), flate2::Compression::default());
        enc.write_all(text.as_bytes()).unwrap();
        enc.finish().unwrap();
    }

    /// MatrixMarket genes × cells, 1-based, column-major entries, as 10x writes it.
    fn mtx_text() -> String {
        let mut s = String::from("%%MatrixMarket matrix coordinate integer general\n%metadata\n4 3 6\n");
        for (c, row) in DENSE.iter().enumerate() {
            for (g, &v) in row.iter().enumerate() {
                if v != 0 {
                    s += &format!("{} {} {}\n", g + 1, c + 1, v);
                }
            }
        }
        s
    }

    fn features_text(three_cols: bool) -> String {
        (0..4)
            .map(|g| if three_cols { format!("{}\t{}\tGene Expression\n", IDS[g], GENES[g]) } else { format!("{}\t{}\n", IDS[g], GENES[g]) })
            .collect()
    }

    fn barcodes_text() -> String {
        BARCODES.iter().map(|b| format!("{b}\n")).collect()
    }

    /// Writes `matrix.mtx`, `barcodes.tsv`, `features.tsv` into `dir`, gzipped when `gz`.
    fn write_mtx_dir(dir: &Path, gz: bool) {
        std::fs::create_dir_all(dir).unwrap();
        let put = |name: &str, text: &str| {
            if gz {
                gz_write(&dir.join(format!("{name}.gz")), text);
            } else {
                std::fs::write(dir.join(name), text).unwrap();
            }
        };
        put("matrix.mtx", &mtx_text());
        put("barcodes.tsv", &barcodes_text());
        put("features.tsv", &features_text(true));
    }

    /// Asserts the fixture came back as cells × genes with the expected names and values.
    fn assert_fixture(m: &TenxMatrix, label: &str) {
        assert_eq!(m.barcodes, BARCODES, "{label}: barcodes");
        assert_eq!(m.gene_names, GENES, "{label}: gene names");
        assert_eq!(m.counts.nrows(), 3, "{label}: cells");
        assert_eq!(m.counts.ncols(), 4, "{label}: genes");
        let got: Vec<Vec<u32>> = (0..3)
            .map(|r| {
                let row = m.counts.row(r);
                (0..4).map(|g| row.col_indices().iter().position(|&c| c == g).map_or(0, |p| row.values()[p])).collect()
            })
            .collect();
        assert_eq!(got, DENSE.iter().map(|r| r.to_vec()).collect::<Vec<_>>(), "{label}: values");
    }

    #[test]
    fn all_formats_read_the_same_matrix() {
        let d = tmp("all");
        let p = |n: &str| d.join(n);

        write_h5ad_csr(&p("csr.h5ad"));
        write_h5ad_csc(&p("csc.h5ad"));
        write_h5ad_dense(&p("dense.h5ad"));
        write_h5ad_layers(&p("layers.h5ad"));
        write_v2_h5(&p("v2.h5"));
        write_loom(&p("x.loom"));
        write_mtx_dir(&d.join("mtx_plain"), false);
        write_mtx_dir(&d.join("mtx_gz"), true);
        let v2dir = d.join("mtx_v2");
        write_mtx_dir(&v2dir, false);
        std::fs::remove_file(v2dir.join("features.tsv")).unwrap();
        std::fs::write(v2dir.join("genes.tsv"), features_text(false)).unwrap();
        // Cell Ranger-style prefixed names.
        std::fs::write(p("s1_matrix.mtx"), mtx_text()).unwrap();
        std::fs::write(p("s1_barcodes.tsv"), barcodes_text()).unwrap();
        std::fs::write(p("s1_features.tsv"), features_text(true)).unwrap();
        // Genes as rows (default), then cells as rows (header cell "barcode").
        let genes_rows = format!(
            "gene,{}\n{}",
            BARCODES.join(","),
            (0..4).map(|g| format!("{},{}\n", GENES[g], DENSE.iter().map(|r| r[g].to_string()).collect::<Vec<_>>().join(","))).collect::<String>()
        );
        std::fs::write(p("genes.csv"), genes_rows).unwrap();
        let cells_rows = format!(
            "barcode\t{}\n{}",
            GENES.join("\t"),
            (0..3).map(|c| format!("{}\t{}\n", BARCODES[c], DENSE[c].map(|v| v.to_string()).join("\t"))).collect::<String>()
        );
        std::fs::write(p("cells.tsv"), cells_rows).unwrap();

        write_h5ad_csr_unsorted(&p("csr_unsorted.h5ad"));
        for name in ["csr.h5ad", "csr_unsorted.h5ad", "csc.h5ad", "dense.h5ad", "layers.h5ad", "v2.h5", "x.loom", "genes.csv", "cells.tsv", "s1_matrix.mtx"] {
            let m = read_matrix(&p(name)).unwrap_or_else(|e| panic!("{name}: {e:?}"));
            assert_fixture(&m, name);
        }
        for name in ["mtx_plain", "mtx_gz", "mtx_v2"] {
            let m = read_matrix(&d.join(name)).unwrap_or_else(|e| panic!("{name}: {e:?}"));
            assert_fixture(&m, name);
            assert!(m.feature_types.iter().all(|t| t == "Gene Expression"), "{name}: feature types");
        }
        std::fs::remove_dir_all(&d).ok();
    }

    #[test]
    fn h5ad_counts_from_layers_when_x_is_float() {
        let d = tmp("layers");
        let path = d.join("x.h5ad");
        write_h5ad_layers(&path);
        assert_fixture(&read_matrix(&path).unwrap(), "layers");
        std::fs::remove_dir_all(&d).ok();
    }

    #[test]
    fn h5ad_float_x_without_counts_is_an_error() {
        let d = tmp("floatonly");
        let path = d.join("x.h5ad");
        {
            let f = hdf5::File::create(&path).unwrap();
            write_h5ad_frame(&f);
            let normalised: Vec<f64> = [1., 2., 3., 4., 5., 6.].iter().map(|v| v / 2.5 + 0.1).collect();
            write_sparse(&f, "X", "csr_matrix", &normalised, &[0i64, 2, 1, 3, 0, 3], &[0, 2, 4, 6]);
        }
        let err = match read_matrix(&path) {
            Ok(_) => panic!("float-only h5ad must not load"),
            Err(e) => format!("{e:?}"),
        };
        assert!(err.contains("no raw counts"), "{err}");
        std::fs::remove_dir_all(&d).ok();
    }

    #[test]
    fn mtx_rejects_fractional_values() {
        let d = tmp("frac");
        std::fs::write(d.join("matrix.mtx"), "%%MatrixMarket matrix coordinate real general\n4 3 1\n1 1 0.5\n").unwrap();
        std::fs::write(d.join("barcodes.tsv"), barcodes_text()).unwrap();
        std::fs::write(d.join("features.tsv"), features_text(true)).unwrap();
        let err = format!("{:?}", read_matrix(&d).err().expect("fractional count must fail"));
        assert!(err.contains("not a non-negative integer"), "{err}");
        std::fs::remove_dir_all(&d).ok();
    }
}
