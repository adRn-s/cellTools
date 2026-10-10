//! Tile counting for one contig. Rules follow ArchR (`CreateArrow.R`, `MatrixTiles.R`); see docs/SPEC.md.

use anyhow::{Context, Result};
use noodles_core::Region;
use noodles_tabix::io::indexed_reader::Builder;
use std::collections::HashMap;
use std::path::Path;

pub struct Params {
    pub tile: u64,
    pub min_frag: u64,
    pub max_frag: u64,
}

/// Sparse result for one contig: `entries` are `(cell, tile, count)` sorted by `(cell, tile)`.
/// `cell` is a global row index when a whitelist was used, else an index into `names`.
pub struct ContigCounts {
    pub names: Vec<String>,
    pub entries: Vec<(u32, u32, u32)>,
}

/// Number of tiles on a contig, ArchR: `trunc(len / tile) + 1`.
pub fn n_tiles(len: u64, tile: u64) -> u64 {
    len / tile + 1
}

pub fn count_contig(
    frags: &Path,
    index: &noodles_tabix::Index,
    contig: &str,
    len: u64,
    p: &Params,
    whitelist: Option<&HashMap<String, u32>>,
) -> Result<ContigCounts> {
    let mut reader = Builder::default()
        .set_index(index.clone())
        .build_from_path(frags)
        .with_context(|| format!("open {}", frags.display()))?;
    let region = Region::new(contig, ..);
    let mut local: HashMap<String, u32> = HashMap::new();
    let mut names: Vec<String> = Vec::new();
    // key = cell << 32 | tile; one key per insertion
    let mut keys: Vec<u64> = Vec::new();

    for rec in reader.query(&region)? {
        let rec = rec?;
        let line: &str = rec.as_ref();
        let mut f = line.splitn(5, '\t');
        let (_chrom, start, end, bc) = (f.next(), f.next(), f.next(), f.next());
        let (Some(start), Some(end), Some(bc)) = (start, end, bc) else {
            anyhow::bail!("{contig}: malformed fragment line: {line}");
        };
        let start0: u64 = start.parse().with_context(|| format!("bad start in: {line}"))?;
        let end: u64 = end.parse().with_context(|| format!("bad end in: {line}"))?;
        // ArchR reads BED start as `V2 + 1` (1-based) and keeps the end.
        let start1 = start0 + 1;
        if end < start1 {
            continue;
        }
        let width = end - start1 + 1;
        if width < p.min_frag || width > p.max_frag || end > len {
            continue;
        }
        let cell = match whitelist {
            Some(w) => match w.get(bc) {
                Some(&c) => c,
                None => continue,
            },
            None => match local.get(bc) {
                Some(&c) => c,
                None => {
                    let c = names.len() as u32;
                    local.insert(bc.to_string(), c);
                    names.push(bc.to_string());
                    c
                }
            },
        };
        // Tn5 insertions: both fragment ends. ArchR tile index (0-based here) = trunc(pos / tile).
        keys.push((cell as u64) << 32 | (start1 / p.tile));
        keys.push((cell as u64) << 32 | (end / p.tile));
    }

    keys.sort_unstable();
    let mut entries = Vec::new();
    let mut i = 0;
    while i < keys.len() {
        let mut j = i + 1;
        while j < keys.len() && keys[j] == keys[i] {
            j += 1;
        }
        entries.push(((keys[i] >> 32) as u32, keys[i] as u32, (j - i) as u32));
        i = j;
    }
    Ok(ContigCounts { names, entries })
}
