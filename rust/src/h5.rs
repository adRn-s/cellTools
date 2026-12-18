//! Readers for the 10x HDF5 layouts: v3 `filtered_feature_bc_matrix.h5` (`matrix/`) and
//! Cell Ranger v2 (`<genome>/`).
//!
//! 10x stores the matrix as CSC genes×cells. Its column pointers are per cell, so the same
//! arrays read as CSR cells×genes without any reordering.

use anyhow::{Context, Result};
use hdf5::types::{FixedAscii, VarLenAscii, VarLenUnicode};
use hdf5::types::TypeDescriptor as TD;
use hdf5::Group;
use nalgebra_sparse::csr::CsrMatrix;
use std::path::Path;

pub struct TenxMatrix {
    /// cells × genes
    pub counts: CsrMatrix<u32>,
    pub barcodes: Vec<String>,
    pub gene_ids: Vec<String>,
    pub gene_names: Vec<String>,
    pub feature_types: Vec<String>,
}

pub(crate) fn open(path: &Path) -> Result<hdf5::File> {
    hdf5::File::open(path).with_context(|| format!("open {}", path.display()))
}

/// v3 layout: `matrix/{shape,data,indices,indptr,barcodes,features/{id,name,feature_type}}`.
pub fn read_10x_h5(path: &Path) -> Result<TenxMatrix> {
    let f = open(path)?;
    let g = f.group("matrix")?;
    let counts = csc_genes_by_cells(&g)?;
    let barcodes = read_strings(&g.dataset("barcodes")?)?;
    let gene_ids = read_strings(&g.dataset("features/id")?)?;
    let gene_names = read_strings(&g.dataset("features/name")?)?;
    let feature_types = read_strings(&g.dataset("features/feature_type")?)?;
    tenx_checked(counts, barcodes, gene_ids, gene_names, feature_types, path)
}

/// Cell Ranger v2 layout: `<genome>/{shape,data,indices,indptr,barcodes,genes,gene_names}`.
/// Has no feature types, so every feature is Gene Expression.
pub fn read_10x_v2_h5(path: &Path, genome: &str) -> Result<TenxMatrix> {
    let f = open(path)?;
    let g = f.group(genome)?;
    let counts = csc_genes_by_cells(&g)?;
    let barcodes = read_strings(&g.dataset("barcodes")?)?;
    let gene_ids = read_strings(&g.dataset("genes")?)?;
    let gene_names = read_strings(&g.dataset("gene_names")?)?;
    let feature_types = vec!["Gene Expression".to_string(); gene_ids.len()];
    tenx_checked(counts, barcodes, gene_ids, gene_names, feature_types, path)
}

fn tenx_checked(
    counts: CsrMatrix<u32>,
    barcodes: Vec<String>,
    gene_ids: Vec<String>,
    gene_names: Vec<String>,
    feature_types: Vec<String>,
    path: &Path,
) -> Result<TenxMatrix> {
    anyhow::ensure!(
        barcodes.len() == counts.nrows() && gene_ids.len() == counts.ncols(),
        "{}: shape {}x{} inconsistent with barcodes ({}) / features ({})",
        path.display(),
        counts.nrows(),
        counts.ncols(),
        barcodes.len(),
        gene_ids.len()
    );
    Ok(TenxMatrix { counts, barcodes, gene_ids, gene_names, feature_types })
}

/// Counts cells×genes from a 10x CSC genes×cells group (`shape`, `data`, `indices`, `indptr`).
pub(crate) fn csc_genes_by_cells(g: &Group) -> Result<CsrMatrix<u32>> {
    let shape: Vec<i32> = g.dataset("shape")?.read_raw()?;
    let (n_genes, n_cells) = (shape[0] as usize, shape[1] as usize);
    let data: Vec<i32> = g.dataset("data")?.read_raw()?;
    let indices: Vec<i64> = g.dataset("indices")?.read_raw()?;
    let indptr: Vec<i64> = g.dataset("indptr")?.read_raw()?;
    anyhow::ensure!(indptr.len() == n_cells + 1, "indptr length {} != cells + 1 ({})", indptr.len(), n_cells + 1);
    let vals = data
        .into_iter()
        .map(|v| u32::try_from(v).map_err(|_| anyhow::anyhow!("negative count {v} in 10x matrix")))
        .collect::<Result<Vec<u32>>>()?;
    let indices = indices.into_iter().map(|v| v as usize).collect();
    let indptr = indptr.into_iter().map(|v| v as usize).collect();
    crate::matrix_io::csr_sorted(n_cells, n_genes, indptr, indices, vals, "10x matrix")
}

/// Reads a string dataset: fixed-width ASCII (up to 256 bytes), variable-length ASCII or UTF-8.
/// Barcodes keep their stored width (`-10` aggr suffixes survive). Other dtypes are errors.
pub(crate) fn read_strings(ds: &hdf5::Dataset) -> Result<Vec<String>> {
    let name = ds.name();
    Ok(match ds.dtype()?.to_descriptor()? {
        TD::FixedAscii(n) if n <= 32 => fixed_ascii_dyn::<32>(ds)?,
        TD::FixedAscii(n) if n <= 64 => fixed_ascii_dyn::<64>(ds)?,
        TD::FixedAscii(n) if n <= 256 => fixed_ascii_dyn::<256>(ds)?,
        TD::FixedAscii(n) => anyhow::bail!("{name}: string width {n} exceeds 256 bytes"),
        TD::VarLenAscii => ds.read_raw::<VarLenAscii>()?.into_iter().map(|s| s.as_str().to_string()).collect(),
        TD::VarLenUnicode => ds.read_raw::<VarLenUnicode>()?.into_iter().map(|s| s.as_str().to_string()).collect(),
        other => anyhow::bail!("{name}: dtype {other:?} is not a string dataset"),
    })
}

fn fixed_ascii_dyn<const N: usize>(ds: &hdf5::Dataset) -> Result<Vec<String>> {
    let raw: Vec<FixedAscii<N>> = ds.read_raw()?;
    Ok(raw.into_iter().map(|s| s.as_str().trim_end_matches('\0').to_string()).collect())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Writes a 3-gene × 2-cell 10x-style h5, reads it back, checks the transposition.
    #[test]
    fn round_trip_transposes_csc_to_csr() {
        let dir = std::env::temp_dir().join(format!("h5test_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("tiny.h5");
        {
            let f = hdf5::File::create(&path).unwrap();
            let g = f.create_group("matrix").unwrap();
            // genes×cells = 3×2: cell0 has gene0=5, gene2=1; cell1 has gene1=7.
            g.new_dataset_builder().with_data(&[3i64, 2]).create("shape").unwrap();
            g.new_dataset_builder().with_data(&[5i64, 1, 7]).create("data").unwrap();
            g.new_dataset_builder().with_data(&[0i64, 2, 1]).create("indices").unwrap();
            g.new_dataset_builder().with_data(&[0i64, 2, 3]).create("indptr").unwrap();
            let bc: Vec<FixedAscii<18>> = ["AAAC-1", "CCCG-1"]
                .iter()
                .map(|s| FixedAscii::from_ascii(s.as_bytes()).unwrap())
                .collect();
            g.new_dataset_builder().with_data(&bc).create("barcodes").unwrap();
            let feat = g.create_group("features").unwrap();
            let ids: Vec<FixedAscii<64>> = ["g0", "g1", "g2"]
                .iter()
                .map(|s| FixedAscii::from_ascii(s.as_bytes()).unwrap())
                .collect();
            feat.new_dataset_builder().with_data(&ids).create("id").unwrap();
            feat.new_dataset_builder().with_data(&ids.iter().map(|x| FixedAscii::<256>::from_ascii(x.as_bytes()).unwrap()).collect::<Vec<_>>()).create("name").unwrap();
            feat.new_dataset_builder().with_data(&ids.iter().map(|_| FixedAscii::<64>::from_ascii(b"Gene Expression").unwrap()).collect::<Vec<_>>()).create("feature_type").unwrap();
        }
        let m = read_10x_h5(&path).unwrap();
        assert_eq!(m.barcodes, vec!["AAAC-1", "CCCG-1"]);
        assert_eq!(m.gene_ids, vec!["g0", "g1", "g2"]);
        let row0: Vec<(usize, u32)> = m.counts.row(0).col_indices().iter().copied().zip(m.counts.row(0).values().iter().copied()).collect();
        let row1: Vec<(usize, u32)> = m.counts.row(1).col_indices().iter().copied().zip(m.counts.row(1).values().iter().copied()).collect();
        assert_eq!(row0, vec![(0, 5), (2, 1)]);
        assert_eq!(row1, vec![(1, 7)]);
        std::fs::remove_dir_all(&dir).ok();
    }
}
