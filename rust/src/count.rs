//! Counting for one contig, for all three feature sets (tiles, peaks, TSS windows).
//!
//! The only input access is `scan` (`scan_fragments` for a tabix fragments file, `scan_bam` for a
//! BAM). It applies the fragment filters and yields `(cell, start1, end)` per kept fragment;
//! both fragment ends are Tn5 insertions.
//! Tile counting bins the two ends with `trunc(pos / tile)`. Peak and TSS counting asks which
//! features contain each insertion. Rules follow ArchR (`CreateArrow.R`, `MatrixTiles.R`,
//! `MatrixFeatures.R`); see SPEC.md in the internal docs repo.

use anyhow::{Context, Result};
use rust_htslib::bam::{self, Read as _};
use rust_htslib::tbx::{self, Read};
use std::collections::HashMap;
use std::path::Path;

/// Fragment-size window and, for BAM input, the Tn5 offsets and read filters (see `scan_bam`).
pub struct Params {
    pub min_frag: u64,
    pub max_frag: u64,
    /// Input is a BAM (`true`) or a tabix fragments file (`false`).
    pub bam: bool,
    pub bam_tag: Vec<u8>,
    pub offset_plus: i64,
    pub offset_minus: i64,
    pub min_mapq: u8,
    pub drop_dup: bool,
    /// Tile counting follows SnapATAC2 (`paired-insertion`, 0-based tile index) instead of ArchR.
    pub snap: bool,
}

/// Sparse result for one contig: `entries` are `(cell, column, count)` sorted by `(cell, column)`.
/// `cell` is a global row index when a whitelist was used, else an index into `names`.
/// `column` is a tile index (tiles) or a global feature column (peaks, TSS).
pub struct ContigCounts {
    pub names: Vec<String>,
    pub entries: Vec<(u32, u32, u32)>,
}

/// A feature on one contig. `start1` and `end` are 1-based inclusive. `col` is the global column.
pub struct Feature {
    pub start1: u64,
    pub end: u64,
    pub col: u32,
}

/// Number of tiles on a contig. ArchR: `trunc(len / tile) + 1`. SnapATAC2: `ceil(len / tile)`.
pub fn n_tiles(len: u64, tile: u64, snap: bool) -> u64 {
    if snap { len.div_ceil(tile) } else { len / tile + 1 }
}

/// Cell-row resolver shared by the fragments and BAM scanners.
///
/// With a whitelist, `resolve` returns the whitelist row or `None` (barcode skipped).
/// Without one, rows are allocated in first-seen order and collected in `names`.
struct Cells<'a> {
    whitelist: Option<&'a HashMap<String, u32>>,
    local: HashMap<String, u32>,
    names: Vec<String>,
}

impl<'a> Cells<'a> {
    fn new(whitelist: Option<&'a HashMap<String, u32>>) -> Self {
        Self { whitelist, local: HashMap::new(), names: Vec::new() }
    }

    fn resolve(&mut self, bc: &str) -> Option<u32> {
        if let Some(w) = self.whitelist {
            return w.get(bc).copied();
        }
        if let Some(&c) = self.local.get(bc) {
            return Some(c);
        }
        let c = self.names.len() as u32;
        self.local.insert(bc.to_string(), c);
        self.names.push(bc.to_string());
        Some(c)
    }
}

/// ArchR fragment filters on 1-based inclusive `[start1, end]`: size window and chromosome bounds.
fn keep(start1: i64, end: i64, len: u64, p: &Params) -> bool {
    if start1 < 1 || end < start1 {
        return false;
    }
    let width = (end - start1 + 1) as u64;
    width >= p.min_frag && width <= p.max_frag && end as u64 <= len
}

/// Stream the fragments (or BAM pairs) of one contig that pass the filters.
///
/// For every kept fragment calls `sink(cell, start1, end)` with 1-based inclusive coordinates.
/// `cell` is the whitelist row if `whitelist` is set (other barcodes are skipped), else an index
/// into the returned names (first-seen order). Input kind is `p.bam`.
fn scan(
    input: &Path,
    contig: &str,
    len: u64,
    p: &Params,
    whitelist: Option<&HashMap<String, u32>>,
    sink: impl FnMut(u32, u64, u64),
) -> Result<Vec<String>> {
    if p.bam {
        scan_bam(input, contig, len, p, whitelist, sink)
    } else {
        scan_fragments(input, contig, len, p, whitelist, sink)
    }
}

/// Fragments file (tabix). `start1 = BED start + 1` (ArchR reads BED start as `V2 + 1`), `end` kept.
/// Fragments files are taken as already Tn5-shifted (10x), so no offsets are applied.
fn scan_fragments(
    frags: &Path,
    contig: &str,
    len: u64,
    p: &Params,
    whitelist: Option<&HashMap<String, u32>>,
    mut sink: impl FnMut(u32, u64, u64),
) -> Result<Vec<String>> {
    let mut reader =
        tbx::Reader::from_path(frags).with_context(|| format!("open {}", frags.display()))?;
    let tid = reader.tid(contig).with_context(|| format!("contig {contig} not in tabix index"))?;
    reader.fetch(tid, 0, i64::MAX as u64).with_context(|| format!("fetch {contig}"))?;
    let mut cells = Cells::new(whitelist);

    for rec in reader.records() {
        let rec = rec?;
        let line = std::str::from_utf8(&rec).with_context(|| format!("{contig}: non-UTF-8 fragment line"))?;
        let mut f = line.splitn(5, '\t');
        let (_chrom, start, end, bc) = (f.next(), f.next(), f.next(), f.next());
        let (Some(start), Some(end), Some(bc)) = (start, end, bc) else {
            anyhow::bail!("{contig}: malformed fragment line: {line}");
        };
        let start0: i64 = start.parse().with_context(|| format!("bad start in: {line}"))?;
        let end: i64 = end.parse().with_context(|| format!("bad end in: {line}"))?;
        let start1 = start0 + 1;
        if !keep(start1, end, len, p) {
            continue;
        }
        let Some(cell) = cells.resolve(bc) else { continue };
        sink(cell, start1 as u64, end as u64);
    }
    Ok(cells.names)
}

/// One mate of a pair waiting for its partner (SnapATAC2 BAM rule).
enum Half {
    Fwd(i64, i64, String),
    Rev,
    Bad,
}

/// BAM input, ArchR rule (`CreateArrow.R`): keep only proper-pair, forward-strand records (one per pair),
/// `start1 = pos1 + offset_plus`, `end = pos1 + |isize| - 1 + offset_minus` (`pos1` = 1-based leftmost
/// position; defaults +4 / -5). Barcode = `p.bam_tag` aux string; records without it are skipped.
/// ArchR applies no MAPQ, duplicate or secondary/supplementary filter; `p.min_mapq` and `p.drop_dup`
/// are opt-in additions (defaults off), so the default run is the literal ArchR rule.
fn scan_bam(
    bam_path: &Path,
    contig: &str,
    len: u64,
    p: &Params,
    whitelist: Option<&HashMap<String, u32>>,
    mut sink: impl FnMut(u32, u64, u64),
) -> Result<Vec<String>> {
    let mut reader = bam::IndexedReader::from_path(bam_path)
        .with_context(|| format!("open {} (needs a .bai next to it)", bam_path.display()))?;
    reader.fetch(contig).with_context(|| format!("fetch {contig} (contig in BAM header?)"))?;
    let mut cells = Cells::new(whitelist);
    let mut rec = bam::Record::new();
    // SnapATAC2 `make_fragment_file` pairs the two mates, so the pair-level MAPQ / duplicate filters need the mate.
    let mut pending: HashMap<Vec<u8>, Half> = HashMap::new();
    while let Some(r) = reader.read(&mut rec) {
        r.with_context(|| format!("{contig}: BAM read error"))?;
        if p.snap {
            if rec.is_unmapped() || rec.is_secondary() || rec.is_supplementary() || rec.is_quality_check_failed() || !rec.is_proper_pair() {
                continue;
            }
            let bc = match rec.aux(&p.bam_tag) {
                Ok(bam::record::Aux::String(s)) => s.to_owned(),
                _ => continue,
            };
            let this = if rec.mapq() < p.min_mapq || rec.is_duplicate() {
                Half::Bad
            } else if rec.is_reverse() {
                Half::Rev
            } else {
                Half::Fwd(rec.pos(), rec.insert_size(), bc)
            };
            let Some(prev) = pending.remove(rec.qname()) else {
                pending.insert(rec.qname().to_vec(), this);
                continue;
            };
            let (pos0, isize, bc) = match (prev, this) {
                (Half::Fwd(a, b, c), Half::Rev) | (Half::Rev, Half::Fwd(a, b, c)) => (a, b, c),
                _ => continue,
            };
            let start0 = pos0 + p.offset_plus;
            let end = pos0 + isize.abs() + p.offset_minus;
            if end <= start0 || !keep(start0 + 1, end, len, p) {
                continue;
            }
            let Some(cell) = cells.resolve(&bc) else { continue };
            sink(cell, (start0 + 1) as u64, end as u64);
            continue;
        }
        if !rec.is_proper_pair() || rec.is_reverse() {
            continue;
        }
        if rec.mapq() < p.min_mapq || (p.drop_dup && rec.is_duplicate()) {
            continue;
        }
        let bc = match rec.aux(&p.bam_tag) {
            Ok(bam::record::Aux::String(s)) => s,
            _ => continue,
        };
        let pos1 = rec.pos() + 1;
        let start1 = pos1 + p.offset_plus;
        let end = pos1 + rec.insert_size().abs() - 1 + p.offset_minus;
        // ArchR `.bamToTmp` also hard-codes `end - start >= 10` (so width >= 11) on top of --min-frag-size; fragment files have no such rule.
        if end - start1 < 10 || !keep(start1, end, len, p) {
            continue;
        }
        let Some(cell) = cells.resolve(bc) else { continue };
        sink(cell, start1 as u64, end as u64);
    }
    Ok(cells.names)
}

/// Run-length encode sorted-or-not `cell << 32 | column` keys into `(cell, column, count)`.
fn runs(mut keys: Vec<u64>) -> Vec<(u32, u32, u32)> {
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
    entries
}

/// Tile counts for one contig.
///
/// ArchR (default): column = `trunc(pos1 / tile)` for both ends, one count per insertion.
/// SnapATAC2 (`p.snap`, `paired-insertion`): column = `(pos1 - 1) / tile` (0-based position of the base),
/// and a fragment whose two insertions fall in the same tile counts once for that tile.
pub fn count_tiles(
    frags: &Path,
    contig: &str,
    len: u64,
    tile: u64,
    p: &Params,
    whitelist: Option<&HashMap<String, u32>>,
) -> Result<ContigCounts> {
    // key = cell << 32 | tile
    let mut keys: Vec<u64> = Vec::new();
    let names = scan(frags, contig, len, p, whitelist, |cell, s, e| {
        let c = (cell as u64) << 32;
        if p.snap {
            let (a, b) = ((s - 1) / tile, (e - 1) / tile);
            keys.push(c | a);
            if b != a {
                keys.push(c | b);
            }
        } else {
            keys.push(c | (s / tile));
            keys.push(c | (e / tile));
        }
    })?;
    Ok(ContigCounts { names, entries: runs(keys) })
}

/// Feature counts for one contig. `feats` must be sorted by `start1`.
///
/// An insertion at 1-based position `pos` is counted once for every feature with
/// `start1 <= pos <= end` (ArchR `findOverlaps` on width-1 ranges; overlapping features all count).
/// Lookup: `max_end[i]` is the largest `end` in `feats[..=i]`. Walking left from the last feature with
/// `start1 <= pos` stops as soon as `max_end < pos`, so each insertion touches only candidates.
pub fn count_features(
    frags: &Path,
    contig: &str,
    len: u64,
    p: &Params,
    whitelist: Option<&HashMap<String, u32>>,
    feats: &[Feature],
) -> Result<ContigCounts> {
    debug_assert!(feats.windows(2).all(|w| w[0].start1 <= w[1].start1));
    let mut max_end = Vec::with_capacity(feats.len());
    let mut m = 0u64;
    for f in feats {
        m = m.max(f.end);
        max_end.push(m);
    }
    let mut keys: Vec<u64> = Vec::new();
    let mut hit: Vec<u32> = Vec::new();
    let names = scan(frags, contig, len, p, whitelist, |cell, s, e| {
        // SnapATAC2 `paired-insertion`: a fragment counts once for a feature holding both insertions.
        hit.clear();
        for pos in [s, e] {
            let from = hit.len();
            let mut i = feats.partition_point(|f| f.start1 <= pos);
            while i > 0 {
                i -= 1;
                if max_end[i] < pos {
                    break;
                }
                if feats[i].end >= pos && !(p.snap && hit[..from].contains(&feats[i].col)) {
                    hit.push(feats[i].col);
                }
            }
        }
        keys.extend(hit.iter().map(|&c| (cell as u64) << 32 | c as u64));
    })?;
    Ok(ContigCounts { names, entries: runs(keys) })
}
