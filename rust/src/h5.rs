//! Reader for 10x `filtered_feature_bc_matrix.h5`.
//!
//! 10x stores the matrix as CSC genes×cells. Reading `indptr` over barcodes gives
//! CSR cells×genes directly.

use anyhow::{Context, Result};
use hdf5::types::FixedAscii;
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

pub fn read_10x_h5(path: &Path) -> Result<TenxMatrix> {
    let f = hdf5::File::open(path).with_context(|| format!("open {}", path.display()))?;
    let shape: Vec<i32> = f.dataset("matrix/shape")?.read_raw()?;
    let (n_genes, n_cells) = (shape[0] as usize, shape[1] as usize);
    let data: Vec<i32> = f.dataset("matrix/data")?.read_raw()?;
    let indices: Vec<i64> = f.dataset("matrix/indices")?.read_raw()?;
    let indptr: Vec<i64> = f.dataset("matrix/indptr")?.read_raw()?;
    let barcodes = barcode_column(&f, "matrix/barcodes")?;
    let gene_ids = ascii_column::<64>(&f, "matrix/features/id")?;
    let gene_names = ascii_column::<256>(&f, "matrix/features/name")?;
    let feature_types = ascii_column::<64>(&f, "matrix/features/feature_type")?;
    anyhow::ensure!(
        indptr.len() == n_cells + 1 && barcodes.len() == n_cells && gene_ids.len() == n_genes,
        "matrix/shape {n_genes}x{n_cells} inconsistent with indptr/barcodes/features"
    );

    // CSC genes×cells → CSR cells×genes: count per barcode, then scatter.
    let mut row_counts = vec![0usize; n_cells];
    for c in 0..n_cells {
        row_counts[c] = (indptr[c + 1] - indptr[c]) as usize;
    }
    let nnz = data.len();
    let mut csr_offsets = vec![0usize; n_cells + 1];
    for c in 0..n_cells {
        csr_offsets[c + 1] = csr_offsets[c] + row_counts[c];
    }
    let _ = nnz;
    // `indices` in CSC are gene indices for each cell column c; barcode index = column.
    let mut cols = Vec::with_capacity(data.len());
    let mut vals = Vec::with_capacity(data.len());
    for c in 0..n_cells {
        for p in indptr[c] as usize..indptr[c + 1] as usize {
            cols.push(indices[p] as usize);
            vals.push(data[p] as u32);
        }
    }
    let counts = CsrMatrix::try_from_csr_data(n_cells, n_genes, csr_offsets, cols, vals)
        .map_err(|e| anyhow::anyhow!("invalid CSR from h5: {e:?}"))?;

    Ok(TenxMatrix {
        counts,
        barcodes,
        gene_ids,
        gene_names,
        feature_types,
    })
}

fn ascii_column<const N: usize>(f: &hdf5::File, name: &str) -> Result<Vec<String>> {
    let raw: Vec<FixedAscii<N>> = f.dataset(name)?.read_raw()?;
    Ok(raw.into_iter().map(|s| s.as_str().trim_end_matches('\0').to_string()).collect())
}

/// Barcodes read at their stored fixed width (`-10` aggr suffixes survive). Errors on any dtype
/// that is not a supported ASCII string instead of truncating.
fn barcode_column(f: &hdf5::File, name: &str) -> Result<Vec<String>> {
    use hdf5::types::TypeDescriptor as TD;
    let ds = f.dataset(name)?;
    match ds.dtype()?.to_descriptor()? {
        TD::FixedAscii(n) if n <= 32 => fixed_ascii_dyn::<32>(&ds),
        TD::FixedAscii(n) if n <= 64 => fixed_ascii_dyn::<64>(&ds),
        TD::FixedAscii(n) => anyhow::bail!("{name}: barcode width {n} exceeds 64 bytes"),
        other => anyhow::bail!("{name}: barcode dtype {other:?} is not a fixed ASCII string"),
    }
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
