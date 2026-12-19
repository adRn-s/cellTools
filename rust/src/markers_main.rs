//! cellMarkers-rs: marker genes per group. Wilcoxon rank-sum (default, Seurat's pre-filter); --test mast and pseudobulk run an R subprocess (contract section 10).
//!
//! Contract: docs/cellstudio/markers_contract.md (sections 1 to 4). X (log1p normalised, CSR) of a
//! cluster store is read read-only and transposed once into per-gene lists sorted by value. Every
//! contrast is then one parallel pass over the genes: the zeros form one tied block, and the counts,
//! means, rank sums and tie term all come out of the same walk. Nothing is densified; the store is
//! never written.

use anndata::{AnnData, AnnDataOp, AxisArraysOp, Backend};
use anndata_zarr::Zarr;
use anyhow::{bail, Context, Result};
use celltools_graph::decisions::Decisions;
use celltools_graph::verbosity::{Verbosity, VerbosityArg};
use celltools_graph::doublet_io::read_csr;
use celltools_graph::seed::mix;
use clap::Parser;
use nalgebra_sparse::csr::CsrMatrix;
use polars::prelude::{DataFrame, DataType};
use rand::seq::SliceRandom;
use rand::SeedableRng;
use rand_chacha::ChaCha8Rng;
use rayon::prelude::*;
use serde_json::{json, Map, Value};
use std::borrow::Cow;
use std::collections::{BTreeSet, HashMap, HashSet};
use std::f64::consts::SQRT_2;
use std::fmt;
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};
use std::process::Command;

const NONE: u32 = u32::MAX;
const CAVEAT: &str = "p-values treat every cell as an independent sample, and the clusters were defined from the same data. Use them to rank genes, not as evidence for a population-level effect.";
const MAST_R: &str = include_str!("r/mast.R");
const PSEUDOBULK_R: &str = include_str!("r/pseudobulk.R");
const PB_CAVEAT: &str = "p-values from sample-level pseudobulk counts";
const HEADER: [&str; 19] = [
    "contrast",
    "group_a",
    "group_b",
    "gene",
    "gene_id",
    "n_a",
    "n_b",
    "pct_a",
    "pct_b",
    "mean_a",
    "mean_b",
    "log2fc",
    "z",
    "p",
    "p_adj",
    "score",
    "tested",
    "p_adj_method",
    "within",
];

#[derive(Parser, Debug)]
#[command(
    name = "cellMarkers",
    about = "Marker genes per group: Wilcoxon rank-sum with Seurat's pre-filter, on a cellCluster store",
    after_help = "Usage: --contrast 0,1:2 --contrast 3:rest"
)]
struct Args {
    #[arg(
        short,
        long,
        help = "Cluster store (05_cluster.zarr). Read only; never written, never copied. X = log1p normalised, all genes"
    )]
    input: PathBuf,
    #[arg(
        short,
        long,
        help = "TSV to write (must end in .tsv). Written next to it: <stem>.csv (same table) and <stem>.cellMarkers.decisions.json"
    )]
    output: PathBuf,
    #[arg(
        long,
        default_value = "leiden",
        help = "Group column: an obs column of the store or a --metadata column (categorical: strings, or integers read as labels; a metadata column may have at most 100 distinct values)"
    )]
    groupby: String,
    #[arg(
        long,
        help = "TSV: header row; first column = barcode (matches the store's obs_names exactly); other columns = metadata, read as text; empty value = NA. Names must be unique and must not equal an obs column of the store"
    )]
    metadata: Option<PathBuf>,
    #[arg(
        long = "contrast",
        help = "One contrast A:B, repeatable. A and B are comma-separated group labels; B may be 'rest' (all cells not in A, including groups named in no contrast). \
                Suffix @COL=ID1,ID2 runs the contrast only on the cells whose COL (obs or metadata column) is one of the ids; 'rest' then means the other groups inside that subset. \
                ',', ':', '@', '=' and '\\' inside a label or column name are escaped with a backslash, e.g. 'a\\,b:rest'; shell quotes do not replace this, the shell strips them before the tool sees the text. \
                Example: --contrast Ret1:Ret2@leiden=3,4 (with --groupby condition). \
                The two sides must not share a group and neither may be empty. Without --contrast: every group against rest, in group order"
    )]
    contrast: Vec<String>,
    #[arg(
        long,
        default_value = "wilcoxon",
        value_parser = ["wilcoxon", "mast", "pseudobulk"],
        help = "wilcoxon: rank-sum per gene, no R. mast: MAST hurdle model per gene (cdr covariate), needs R with MAST. pseudobulk: edgeR QL F-test on the summed counts (layers/counts) of each sample and side, needs R with edgeR and --sample. mast and pseudobulk run Rscript (see --rscript) and exit 2 when it is missing. Statistic column: wilcoxon z; mast and pseudobulk: |z| equivalent of p, signed by log2fc"
    )]
    test: String,
    #[arg(long, default_value = "true", value_parser = ["true", "false"], help = "true: tie-corrected variance and continuity correction (R wilcox.test, scipy mannwhitneyu asymptotic). false: scanpy's default, no tie term, no continuity correction")]
    tie_correct: String,
    #[arg(long, default_value = "seurat", value_parser = ["seurat", "scanpy"], help = "seurat: log2(mean(expm1 x)+1) in A minus the same in B. scanpy: log2((expm1(mean x_A)+1e-9)/(expm1(mean x_B)+1e-9))")]
    logfc_method: String,
    #[arg(
        long,
        default_value_t = 0.25,
        help = "Fold-change filter on log2fc (>= 0)"
    )]
    min_logfc: f64,
    #[arg(
        long,
        default_value_t = 0.08,
        help = "A gene is tested if max(pct_a, pct_b) >= min_pct (in [0, 1])"
    )]
    min_pct: f64,
    #[arg(long, default_value = "true", value_parser = ["true", "false"], help = "true: test only genes with log2fc >= min_logfc (up in A); false: abs(log2fc) >= min_logfc")]
    only_pos: String,
    #[arg(
        long,
        help = "Downsample each side of a contrast to at most N cells (seeded, deterministic for seed, contrast order and input), before every statistic"
    )]
    max_cells_per_group: Option<usize>,
    #[arg(long, default_value = "bh", value_parser = ["bh", "holm"], help = "Multiple-testing correction over all genes of the store")]
    p_adjust: String,
    #[arg(
        long,
        help = "Write every gene detected in at least one cell of the contrast, tested or not (column tested)"
    )]
    write_all: bool,
    #[arg(
        env = "CELLTOOLS_SEED",
        long,
        default_value = "0",
        value_parser = celltools_graph::seed::parse,
        help = "Seed of the downsampling (--max-cells-per-group)"
    )]
    seed: u64,
    #[arg(
        long,
        help = "Rscript for --test mast and pseudobulk. Default: the CELLMARKERS_RSCRIPT env var, else Rscript on PATH"
    )]
    rscript: Option<PathBuf>,
    #[arg(
        long,
        help = "pseudobulk only, required: obs or --metadata column with the sample (donor, lane) of each cell. Metadata: at most 100 distinct values"
    )]
    sample: Option<String>,
    #[arg(
        long,
        default_value_t = 10,
        help = "pseudobulk only: a (sample, side) profile with fewer cells is dropped; each side needs at least 3 samples"
    )]
    min_cells: usize,
    #[arg(
        long,
        default_value = "auto",
        value_parser = ["auto", "group", "sample+group"],
        help = "pseudobulk only: auto = ~sample+group when every kept sample has a profile on both sides, else ~group"
    )]
    design: String,
    #[arg(short = 'p', long, default_value_t = 16, help = "Threads")]
    threads: usize,
    #[command(flatten)]
    verbose: VerbosityArg,
}

/// Invalid arguments or input: exit 2. Anything else is a runtime error: exit 1.
#[derive(Debug)]
struct Usage(String);

impl fmt::Display for Usage {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.0)
    }
}

impl std::error::Error for Usage {}

fn usage(msg: impl Into<String>) -> anyhow::Error {
    anyhow::Error::new(Usage(msg.into()))
}

fn main() {
    let a = Args::parse();
    if let Err(e) = run(&a) {
        eprintln!("cellMarkers: {e:#}");
        std::process::exit(if e.downcast_ref::<Usage>().is_some() {
            2
        } else {
            1
        });
    }
}

/// A contrast: groups (indices into the sorted group list) on side A and on side B (None = rest), in
/// the cells of `within` (column, ids) when given.
struct Contrast {
    a: Vec<usize>,
    b: Option<Vec<usize>>,
    within: Option<(String, Vec<String>)>,
    /// `COL=id+id` of the subset; the `within` column of the table. Empty without a subset.
    within_label: String,
    name: String,
    a_name: String,
    b_name: String,
}

impl Contrast {
    fn new(
        a: Vec<usize>,
        b: Option<Vec<usize>>,
        within: Option<(String, Vec<String>)>,
        groups: &[String],
    ) -> Self {
        let join = |ix: &[usize]| {
            ix.iter()
                .map(|&i| groups[i].as_str())
                .collect::<Vec<_>>()
                .join("+")
        };
        let a_name = join(&a);
        let b_name = b.as_deref().map_or("rest".to_string(), join);
        let within_label = within
            .as_ref()
            .map_or_else(String::new, |(col, ids)| format!("{col}={}", ids.join("+")));
        let name = if within_label.is_empty() {
            format!("{a_name} vs {b_name}")
        } else {
            format!("{a_name} vs {b_name} in {within_label}")
        };
        Self {
            a,
            b,
            within,
            within_label,
            name,
            a_name,
            b_name,
        }
    }
}

/// Splits on `sep` outside backslash escapes; the segments keep their escapes.
fn split_raw(s: &str, sep: char) -> Vec<&str> {
    let mut out = Vec::new();
    let mut start = 0;
    let mut esc = false;
    for (i, ch) in s.char_indices() {
        if esc {
            esc = false;
        } else if ch == '\\' {
            esc = true;
        } else if ch == sep {
            out.push(&s[start..i]);
            start = i + ch.len_utf8();
        }
    }
    out.push(&s[start..]);
    out
}

/// Drops the backslash escapes of a segment from `split_raw`.
fn unescape(s: &str) -> String {
    let mut out = String::with_capacity(s.len());
    let mut it = s.chars();
    while let Some(c) = it.next() {
        if c == '\\' {
            match it.next() {
                Some(n) => out.push(n),
                None => out.push('\\'),
            }
        } else {
            out.push(c);
        }
    }
    out
}

fn parse_side(text: &str, raw: &str, side: &str) -> Result<Vec<String>> {
    let mut out: Vec<String> = Vec::new();
    for seg in split_raw(text, ',') {
        let label = unescape(seg);
        if label.is_empty() {
            return Err(usage(format!(
                "contrast \"{raw}\": side {side} has an empty group label"
            )));
        }
        if !out.contains(&label) {
            out.push(label);
        }
    }
    Ok(out)
}

fn parse_contrast(
    raw: &str,
    groups: &[String],
    gidx: &HashMap<String, usize>,
    groupby: &str,
) -> Result<Contrast> {
    let parts = split_raw(raw, '@');
    let sides = split_raw(parts[0], ':');
    if parts.len() > 2 || sides.len() != 2 {
        return Err(usage(format!(
            "contrast \"{raw}\": expected A:B or A:B@COL=ID1,ID2, with one unescaped ':' and at most one '@'"
        )));
    }
    let within = parts.get(1).map(|w| parse_within(w, raw)).transpose()?;
    let resolve = |labels: &[String]| -> Result<Vec<usize>> {
        labels
            .iter()
            .map(|l| {
                gidx.get(l).copied().ok_or_else(|| {
                    usage(format!(
                        "contrast \"{raw}\": group \"{l}\" not found in column \"{groupby}\""
                    ))
                })
            })
            .collect()
    };
    let a = resolve(&parse_side(sides[0], raw, "A")?)?;
    let b = if sides[1] == "rest" {
        None
    } else {
        Some(resolve(&parse_side(sides[1], raw, "B")?)?)
    };
    if let Some(b) = &b {
        if let Some(&shared) = b.iter().find(|g| a.contains(g)) {
            return Err(usage(format!(
                "contrast \"{raw}\": group \"{}\" is on both sides",
                groups[shared]
            )));
        }
    }
    Ok(Contrast::new(a, b, within, groups))
}

/// `COL=ID1,ID2` after '@': the cells whose COL is one of the ids. Escapes as in the sides.
fn parse_within(text: &str, raw: &str) -> Result<(String, Vec<String>)> {
    let kv = split_raw(text, '=');
    if kv.len() != 2 {
        return Err(usage(format!(
            "contrast \"{raw}\": expected COL=ID1,ID2 after '@', with one unescaped '='"
        )));
    }
    let col = unescape(kv[0]);
    if col.is_empty() {
        return Err(usage(format!(
            "contrast \"{raw}\": empty column name after '@'"
        )));
    }
    let mut ids: Vec<String> = Vec::new();
    for seg in split_raw(kv[1], ',') {
        let id = unescape(seg);
        if id.is_empty() {
            return Err(usage(format!(
                "contrast \"{raw}\": empty id for column \"{col}\""
            )));
        }
        if !ids.contains(&id) {
            ids.push(id);
        }
    }
    Ok((col, ids))
}

fn str_column(df: &DataFrame, name: &str) -> Option<Vec<Option<String>>> {
    let s = df.column(name).ok()?;
    Some(
        (0..s.len())
            .map(|i| match s.get(i) {
                Ok(v) if !v.is_null() => Some(
                    v.get_str()
                        .map(str::to_string)
                        .unwrap_or_else(|| v.to_string().trim_matches('"').to_string()),
                ),
                _ => None,
            })
            .collect(),
    )
}

/// A metadata table (contract section 9), aligned to the store cells: one value per cell and column;
/// None = empty value (NA).
struct Metadata {
    path: PathBuf,
    rows: usize,
    names: Vec<String>,
    cols: Vec<Vec<Option<String>>>,
}

impl Metadata {
    fn get(&self, name: &str) -> Option<&[Option<String>]> {
        let k = self.names.iter().position(|n| n == name)?;
        Some(&self.cols[k])
    }

    fn na(&self, name: &str) -> usize {
        self.get(name)
            .map_or(0, |v| v.iter().filter(|x| x.is_none()).count())
    }
}

/// Values of an obs column (as strings) or of a metadata column, one per store cell. Rule 4 keeps the
/// two name spaces apart.
fn column<'a>(
    name: &str,
    obs: &DataFrame,
    meta: Option<&'a Metadata>,
) -> Option<Cow<'a, [Option<String>]>> {
    if let Some(v) = meta.and_then(|m| m.get(name)) {
        return Some(Cow::Borrowed(v));
    }
    str_column(obs, name).map(Cow::Owned)
}

/// Rule 5: a metadata column with more than 100 distinct values cannot be a group or a within column.
fn check_cardinality(name: &str, vals: &[Option<String>]) -> Result<()> {
    let n = vals.iter().flatten().collect::<HashSet<_>>().len();
    if n > 100 {
        return Err(usage(format!(
            "metadata column \"{name}\" has {n} distinct values; at most 100 can be used as groupby or within"
        )));
    }
    Ok(())
}

/// Reads the `--metadata` TSV (contract section 9, rules 1 to 4). Rows that are not cells of the store
/// are ignored, with one warning.
fn load_metadata(
    path: &Path,
    barcodes: &[String],
    obs_cols: &[String],
    warnings: &mut Vec<String>,
) -> Result<Metadata> {
    let shown = path.display();
    let text =
        std::fs::read_to_string(path).map_err(|e| usage(format!("--metadata {shown}: {e}")))?;
    let mut lines = text.lines();
    let header = lines
        .next()
        .ok_or_else(|| usage(format!("--metadata {shown}: empty file")))?;
    let head: Vec<&str> = header.split('\t').collect();
    let names: Vec<String> = head[1..].iter().map(|s| s.to_string()).collect();
    for (k, nm) in names.iter().enumerate() {
        if nm.is_empty() {
            return Err(usage(format!(
                "--metadata {shown}: header field {} has an empty name",
                k + 2
            )));
        }
        if names[..k].contains(nm) {
            return Err(usage(format!(
                "--metadata {shown}: duplicate column \"{nm}\""
            )));
        }
        if obs_cols.contains(nm) {
            return Err(usage(format!(
                "--metadata {shown}: column \"{nm}\" has the name of an obs column of the store"
            )));
        }
    }
    let mut row_of: HashMap<&str, usize> = HashMap::new();
    let mut vals: Vec<Vec<Option<String>>> = vec![Vec::new(); names.len()];
    for (i, line) in lines.enumerate() {
        let f: Vec<&str> = line.split('\t').collect();
        let lineno = i + 2;
        if f.len() != head.len() {
            return Err(usage(format!(
                "--metadata {shown}: line {lineno} has {} fields, the header has {}",
                f.len(),
                head.len()
            )));
        }
        if f[0].is_empty() {
            return Err(usage(format!(
                "--metadata {shown}: line {lineno} has an empty barcode"
            )));
        }
        if row_of.insert(f[0], i).is_some() {
            return Err(usage(format!(
                "--metadata {shown}: duplicate barcode \"{}\"",
                f[0]
            )));
        }
        for (k, col) in vals.iter_mut().enumerate() {
            let v = f[k + 1];
            col.push((!v.is_empty()).then(|| v.to_string()));
        }
    }
    let missing: Vec<&str> = barcodes
        .iter()
        .map(String::as_str)
        .filter(|b| !row_of.contains_key(b))
        .collect();
    if !missing.is_empty() {
        let first: Vec<&str> = missing.iter().take(5).copied().collect();
        return Err(usage(format!(
            "--metadata {shown}: {} store cells are missing from the file, e.g. {}",
            missing.len(),
            first.join(", ")
        )));
    }
    let store: HashSet<&str> = barcodes.iter().map(String::as_str).collect();
    let extra = row_of.keys().filter(|b| !store.contains(*b)).count();
    if extra > 0 {
        warnings.push(format!(
            "--metadata {shown}: {extra} rows are not cells of the store and are ignored"
        ));
    }
    let cols: Vec<Vec<Option<String>>> = vals
        .iter()
        .map(|v| {
            barcodes
                .iter()
                .map(|b| v[row_of[b.as_str()]].clone())
                .collect()
        })
        .collect();
    Ok(Metadata {
        path: std::path::absolute(path)?,
        rows: row_of.len(),
        names,
        cols,
    })
}

/// Per-gene offsets into the entry list, and the entries (value, cell).
type Csc = (Vec<usize>, Vec<(f32, u32)>);

/// CSR (cells x genes) -> per-gene lists of the positive entries (value, cell), sorted by value.
fn to_csc(x: &CsrMatrix<f32>, g: usize) -> Result<Csc> {
    let (indptr, cols, vals) = x.csr_data();
    if vals.iter().any(|&v| !v.is_finite() || v < 0.0) {
        return Err(usage(
            "X has negative or non-finite values; cellMarkers expects log1p-normalised data",
        ));
    }
    let mut ptr = vec![0usize; g + 1];
    for (p, &c) in cols.iter().enumerate() {
        if vals[p] > 0.0 {
            ptr[c + 1] += 1;
        }
    }
    for j in 0..g {
        ptr[j + 1] += ptr[j];
    }
    let mut fill = ptr.clone();
    let mut ent = vec![(0f32, 0u32); ptr[g]];
    for r in 0..indptr.len() - 1 {
        for p in indptr[r]..indptr[r + 1] {
            let v = vals[p];
            if v > 0.0 {
                let c = cols[p];
                ent[fill[c]] = (v, r as u32);
                fill[c] += 1;
            }
        }
    }
    Ok((ptr, ent))
}

#[derive(Clone, Copy, Default)]
struct Stat {
    ca: usize,
    cb: usize,
    pa: f64,
    pb: f64,
    ma: f64,
    mb: f64,
    lfc: f64,
    z: f64,
    p: f64,
    tested: bool,
}

struct Ctx<'a> {
    /// per cell: 0 not in the contrast, 1 side A, 2 side B (after downsampling)
    side: &'a [u8],
    na: usize,
    nb: usize,
    tie: bool,
    scanpy_lfc: bool,
    min_pct: f64,
    min_logfc: f64,
    only_pos: bool,
}

/// Statistics of one gene over the cells of one contrast. `ents`: the gene's positive entries sorted
/// by value. The zeros of the test sample are one tied block below all of them.
fn gene_stat(ents: &[(f32, u32)], c: &Ctx) -> Stat {
    let mut cnt = [0usize; 2];
    let mut sx = [0f64; 2];
    let mut se = [0f64; 2];
    let mut ps = [0f64; 2];
    let mut tsum = 0f64;
    let mut seen = 0usize; // kept positive cells before this block
    let mut k = 0;
    while k < ents.len() {
        let v = ents[k].0;
        let mut j = k + 1;
        while j < ents.len() && ents[j].0 == v {
            j += 1;
        }
        let block = &ents[k..j];
        let tc = block.iter().filter(|e| c.side[e.1 as usize] != 0).count();
        if tc > 0 {
            let mid = seen as f64 + (tc as f64 + 1.0) / 2.0; // mean position within the test sample, zeros excluded
            let vf = v as f64;
            let ev = vf.exp_m1();
            for e in block {
                let s = c.side[e.1 as usize];
                if s != 0 {
                    let s = (s - 1) as usize;
                    cnt[s] += 1;
                    sx[s] += vf;
                    se[s] += ev;
                    ps[s] += mid;
                }
            }
            let t = tc as f64;
            tsum += t * t * t - t;
            seen += tc;
        }
        k = j;
    }
    let (ca, cb) = (cnt[0], cnt[1]);
    let (nfa, nfb) = (c.na as f64, c.nb as f64);
    let (pa, pb) = (ca as f64 / nfa, cb as f64 / nfb);
    let (ma, mb) = (sx[0] / nfa, sx[1] / nfb);
    let lfc = if c.scanpy_lfc {
        ((ma.exp_m1() + 1e-9) / (mb.exp_m1() + 1e-9)).log2()
    } else {
        (se[0] / nfa + 1.0).log2() - (se[1] / nfb + 1.0).log2()
    };
    let mut st = Stat {
        ca,
        cb,
        pa,
        pb,
        ma,
        mb,
        lfc,
        z: 0.0,
        p: 1.0,
        tested: false,
    };
    let pass_pct = pa.max(pb) >= c.min_pct;
    let pass_lfc = if c.only_pos {
        lfc >= c.min_logfc
    } else {
        lfc.abs() >= c.min_logfc
    };
    if !(pass_pct && pass_lfc) {
        return st;
    }
    st.tested = true;

    let nf = nfa + nfb;
    let zeros = (c.na + c.nb - seen) as f64;
    let rank_a = zeros * ca as f64 + ps[0] + (c.na - ca) as f64 * (zeros + 1.0) / 2.0;
    if c.tie {
        let u = rank_a - nfa * (nfa + 1.0) / 2.0;
        let d = u - nfa * nfb / 2.0;
        let t = zeros * zeros * zeros - zeros + tsum;
        let var = nfa * nfb / 12.0 * ((nf + 1.0) - t / (nf * (nf - 1.0)));
        if var > 0.0 {
            // scipy mannwhitneyu(use_continuity=True): |z| = (|U - mu| - 0.5) / sigma; p two-sided, 1 when negative
            let zc = (d.abs() - 0.5) / var.sqrt();
            st.z = if d > 0.0 {
                zc.max(0.0)
            } else if d < 0.0 {
                -zc.max(0.0)
            } else {
                0.0
            };
            st.p = libm::erfc(zc / SQRT_2).min(1.0);
        }
    } else {
        // scanpy rank_genes_groups default: no tie term, no continuity correction
        let var = nfa * nfb * (nf + 1.0) / 12.0;
        if var > 0.0 {
            let z = (rank_a - nfa * (nf + 1.0) / 2.0) / var.sqrt();
            st.z = z;
            st.p = libm::erfc(z.abs() / SQRT_2).min(1.0);
        }
    }
    st
}

/// Random subset of `cap` cells of side `which` (the others become 0), seeded by `rng`.
fn downsample(side: &mut [u8], which: u8, cap: usize, rng: &mut ChaCha8Rng) {
    let mut idx: Vec<u32> = (0..side.len() as u32)
        .filter(|&c| side[c as usize] == which)
        .collect();
    if idx.len() <= cap {
        return;
    }
    let (_, dropped) = idx.partial_shuffle(rng, cap);
    for &c in dropped.iter() {
        side[c as usize] = 0;
    }
}

/// Adjusted p for the tested genes `order` (already sorted by p, then |z| desc, then gene index).
/// `m` = genes in the store. Writes into `out[gene]`.
fn adjust(order: &[usize], st: &[Stat], m: usize, holm: bool, out: &mut [f64]) {
    let t = order.len();
    let mut v: Vec<f64> = (0..t)
        .map(|i| {
            let p = st[order[i]].p;
            if holm {
                (m - i) as f64 * p
            } else {
                m as f64 * p / (i + 1) as f64
            }
        })
        .collect();
    if holm {
        let mut cur = 0f64;
        for x in v.iter_mut() {
            cur = cur.max(*x);
            *x = cur;
        }
    } else {
        let mut cur = 1f64;
        for x in v.iter_mut().rev() {
            cur = cur.min(*x);
            *x = cur;
        }
    }
    for (i, &g) in order.iter().enumerate() {
        out[g] = v[i].min(1.0);
    }
}

/// Aggregated marker score, per contrast over the significant tested genes (`p_adj < 0.05`):
/// `minmax((minmax(-log10 p_adj) * 3 + minmax(|log2fc|) * 7) * pct_a * (1 - pct_b))`.
/// `p_adj = 0` is clamped to 1e-300. A constant term scales to 0. Other genes get NaN (empty cell).
fn marker_score(tested: &[usize], st: &[Stat], padj: &[f64]) -> Vec<f64> {
    let mut out = vec![f64::NAN; st.len()];
    let sig: Vec<usize> = tested.iter().copied().filter(|&j| padj[j] < 0.05).collect();
    if sig.is_empty() {
        return out;
    }
    fn minmax(v: &mut [f64]) {
        let lo = v.iter().copied().fold(f64::INFINITY, f64::min);
        let hi = v.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        for x in v.iter_mut() {
            *x = if hi > lo { (*x - lo) / (hi - lo) } else { 0.0 };
        }
    }
    let mut sp: Vec<f64> = sig.iter().map(|&j| -padj[j].max(1e-300).log10()).collect();
    let mut sl: Vec<f64> = sig.iter().map(|&j| st[j].lfc.abs()).collect();
    minmax(&mut sp);
    minmax(&mut sl);
    let mut raw: Vec<f64> = sig
        .iter()
        .enumerate()
        .map(|(i, &j)| (sp[i] * 3.0 + sl[i] * 7.0) * st[j].pa * (1.0 - st[j].pb))
        .collect();
    minmax(&mut raw);
    for (i, &j) in sig.iter().enumerate() {
        out[j] = raw[i];
    }
    out
}

/// Shortest round-trip decimal; exponent form below 1e-4; zero is `0`.
fn fnum(x: f64) -> String {
    if x == 0.0 {
        "0".into()
    } else if x.abs() < 1e-4 {
        format!("{x:e}")
    } else {
        format!("{x}")
    }
}

fn write_line(w: &mut impl Write, cells: &[String], csv: bool) -> std::io::Result<()> {
    for (i, c) in cells.iter().enumerate() {
        if i > 0 {
            w.write_all(if csv { b"," } else { b"\t" })?;
        }
        let clean = if c.contains(['\t', '\n', '\r']) {
            c.replace(['\t', '\n', '\r'], " ")
        } else {
            c.clone()
        };
        if csv && clean.contains([',', '"']) {
            w.write_all(b"\"")?;
            w.write_all(clean.replace('"', "\"\"").as_bytes())?;
            w.write_all(b"\"")?;
        } else {
            w.write_all(clean.as_bytes())?;
        }
    }
    w.write_all(b"\n")
}

/// Pseudobulk profiles of one contrast: one per (sample, side) with at least `min_cells` cells.
struct Profiles {
    /// per cell: index into `kept`, NONE outside every kept profile
    of_cell: Vec<u32>,
    /// (sample, side: 1 = A, 2 = B) per kept profile
    kept: Vec<(String, u8)>,
    /// "group" or "sample+group" (the design after auto)
    design: &'static str,
    diag: Value,
}

fn pb_profiles(
    name: &str,
    side: &[u8],
    samples: &[Option<String>],
    min_cells: usize,
    design_arg: &str,
    warnings: &mut Vec<String>,
) -> Result<Profiles> {
    let mut count: HashMap<(&str, u8), usize> = HashMap::new();
    let mut no_sample = 0usize;
    for (c, &s) in side.iter().enumerate() {
        if s == 0 {
            continue;
        }
        match &samples[c] {
            Some(v) => *count.entry((v.as_str(), s)).or_insert(0) += 1,
            None => no_sample += 1,
        }
    }
    if no_sample > 0 {
        warnings.push(format!(
            "contrast \"{name}\": {no_sample} cells have no sample value; they are left out of the pseudobulk profiles"
        ));
    }
    let mut all: Vec<((&str, u8), usize)> = count.into_iter().collect();
    all.sort();
    let mut dropped = Vec::new();
    let mut kept: Vec<(String, u8)> = Vec::new();
    for ((s, w), cells) in all {
        if cells >= min_cells {
            kept.push((s.to_string(), w));
        } else {
            let side = if w == 1 { "a" } else { "b" };
            dropped.push(json!({"sample": s, "side": side, "cells": cells}));
        }
    }
    let n_a = kept.iter().filter(|k| k.1 == 1).count();
    let n_b = kept.len() - n_a;
    if n_a < 3 || n_b < 3 {
        return Err(usage(format!(
            "contrast \"{name}\": pseudobulk needs at least 3 samples per side (a: {n_a}, b: {n_b})"
        )));
    }
    let has = |s: &str, w: u8| kept.iter().any(|(k, v)| k == s && *v == w);
    let both_sides = kept.iter().all(|(s, _)| has(s, 1) && has(s, 2));
    let design: &'static str = match design_arg {
        "group" => "group",
        "sample+group" => "sample+group",
        _ if both_sides => "sample+group",
        _ => "group",
    };
    let index: HashMap<(&str, u8), u32> = kept
        .iter()
        .enumerate()
        .map(|(k, (s, w))| ((s.as_str(), *w), k as u32))
        .collect();
    let mut of_cell = vec![NONE; side.len()];
    for (c, &s) in side.iter().enumerate() {
        if let (true, Some(v)) = (s != 0, &samples[c]) {
            if let Some(&k) = index.get(&(v.as_str(), s)) {
                of_cell[c] = k;
            }
        }
    }
    let diag = json!({"samples_a": n_a, "samples_b": n_b, "design": format!("~{design}"), "dropped": dropped});
    Ok(Profiles { of_cell, kept, design, diag })
}

/// Writes a MatrixMarket coordinate file with 1-based indices.
fn write_mtx<T: fmt::Display>(path: &Path, nrow: usize, ncol: usize, entries: &[(u32, u32, T)]) -> Result<()> {
    let mut w = BufWriter::new(
        std::fs::File::create(path).with_context(|| format!("create {}", path.display()))?,
    );
    writeln!(w, "%%MatrixMarket matrix coordinate real general")?;
    writeln!(w, "{nrow} {ncol} {}", entries.len())?;
    for (i, j, v) in entries {
        writeln!(w, "{i} {j} {v}")?;
    }
    w.flush()?;
    Ok(())
}

/// Inputs of mast.R: expr.mtx (log values of the tested genes in the contrast cells) and cells.tsv.
fn export_mast(
    dir: &Path,
    tested: &[usize],
    ent: &[(f32, u32)],
    ptr: &[usize],
    side: &[u8],
    detected: &[u32],
) -> Result<()> {
    let mut col = vec![NONE; side.len()];
    let mut cells = BufWriter::new(std::fs::File::create(dir.join("cells.tsv"))?);
    writeln!(cells, "group\tcdr")?;
    let mut nc = 0u32;
    for (c, &s) in side.iter().enumerate() {
        if s != 0 {
            col[c] = nc;
            nc += 1;
            writeln!(cells, "{}\t{}", if s == 1 { "A" } else { "B" }, detected[c])?;
        }
    }
    cells.flush()?;
    let mut trip = Vec::new();
    for (i, &j) in tested.iter().enumerate() {
        for &(v, c) in &ent[ptr[j]..ptr[j + 1]] {
            let k = col[c as usize];
            if k != NONE {
                trip.push((i as u32 + 1, k + 1, f64::from(v)));
            }
        }
    }
    write_mtx(&dir.join("expr.mtx"), tested.len(), nc as usize, &trip)
}

/// Inputs of pseudobulk.R: counts.mtx (summed raw counts, all store genes x profiles), profiles.tsv,
/// tested.txt (1-based rows of counts.mtx to test).
fn export_pseudobulk(
    dir: &Path,
    tested: &[usize],
    counts: &CsrMatrix<f32>,
    prof: &Profiles,
    g: usize,
) -> Result<()> {
    let np = prof.kept.len();
    let mut sums = vec![0f64; np * g];
    let (indptr, cols, vals) = counts.csr_data();
    for (r, &k) in prof.of_cell.iter().enumerate() {
        if k == NONE {
            continue;
        }
        let base = k as usize * g;
        for p in indptr[r]..indptr[r + 1] {
            sums[base + cols[p]] += f64::from(vals[p]);
        }
    }
    let mut trip = Vec::new();
    for k in 0..np {
        for j in 0..g {
            let s = sums[k * g + j];
            if s != 0.0 {
                trip.push(((j + 1) as u32, (k + 1) as u32, s));
            }
        }
    }
    write_mtx(&dir.join("counts.mtx"), g, np, &trip)?;
    let mut table = String::from("sample\tside\n");
    for (s, w) in &prof.kept {
        table += &format!("{s}\t{}\n", if *w == 1 { "A" } else { "B" });
    }
    std::fs::write(dir.join("profiles.tsv"), table)?;
    let rows: String = tested.iter().map(|j| format!("{}\n", j + 1)).collect();
    std::fs::write(dir.join("tested.txt"), rows)?;
    Ok(())
}

/// An Rscript that loaded the packages of one external test (`mast` or `pseudobulk`).
struct REngine {
    rscript: PathBuf,
    r: String,
    version: String,
    package: &'static str,
}

/// Checks that `rscript` runs and has the test's packages; missing R is a usage error (exit 2).
fn probe_r(rscript: &Path, test: &str) -> Result<REngine> {
    let (package, needs) = if test == "mast" {
        ("MAST", r#""MAST", "SingleCellExperiment", "Matrix""#)
    } else {
        ("edgeR", r#""edgeR", "Matrix""#)
    };
    let code = format!(
        "for (p in c({needs})) if (!requireNamespace(p, quietly = TRUE)) quit(status = 3); cat(as.character(getRversion()), as.character(packageVersion(\"{package}\")))"
    );
    let missing = || usage(format!("{test} needs R with {package}; not available in this image"));
    let out = Command::new(rscript)
        .args(["--vanilla", "-e", &code])
        .output()
        .map_err(|_| missing())?;
    if !out.status.success() {
        return Err(missing());
    }
    let text = String::from_utf8_lossy(&out.stdout);
    let mut words = text.split_whitespace();
    match (words.next(), words.next()) {
        (Some(r), Some(version)) => Ok(REngine {
            rscript: rscript.to_path_buf(),
            r: r.into(),
            version: version.into(),
            package,
        }),
        _ => Err(missing()),
    }
}

/// Private scratch directory of one external run; removed on drop.
struct TmpDir(PathBuf);

impl TmpDir {
    fn new() -> Result<Self> {
        let nanos = std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)?
            .as_nanos();
        let dir = std::env::temp_dir().join(format!("cellmarkers-{}-{nanos}", std::process::id()));
        std::fs::create_dir_all(&dir).with_context(|| format!("create {}", dir.display()))?;
        Ok(Self(dir))
    }

    fn path(&self) -> &Path {
        &self.0
    }
}

impl Drop for TmpDir {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

/// Writes `script` into `tmp`, runs it on the inputs already there, reads result.tsv: (p, |z|,
/// failed) per exported gene, in order.
fn run_r(
    eng: &REngine,
    name: &str,
    script: &str,
    tmp: &TmpDir,
    extra: &[String],
) -> Result<Vec<(f64, f64, bool)>> {
    let path = tmp.path().join(name);
    std::fs::write(&path, script)?;
    let out = Command::new(&eng.rscript)
        .arg("--vanilla")
        .arg(&path)
        .arg(tmp.path())
        .args(extra)
        .output()
        .with_context(|| format!("run {}", eng.rscript.display()))?;
    if !out.status.success() {
        bail!("{name} failed: {}", String::from_utf8_lossy(&out.stderr).trim());
    }
    let text = std::fs::read_to_string(tmp.path().join("result.tsv")).context("read result.tsv")?;
    text.lines()
        .skip(1)
        .map(|line| {
            let f: Vec<&str> = line.split('\t').collect();
            match f[..] {
                [p, z, failed] => Ok((p.parse::<f64>()?, z.parse::<f64>()?, failed == "1")),
                _ => bail!("{name}: bad result row {line:?}"),
            }
        })
        .collect()
}

fn run(a: &Args) -> Result<()> {
    let v = Verbosity::new("cellMarkers", a.verbose.count);
    if a.output.extension().and_then(|e| e.to_str()) != Some("tsv") {
        return Err(usage(format!(
            "--output must end in .tsv: {}",
            a.output.display()
        )));
    }
    if !(0.0..=1.0).contains(&a.min_pct) {
        return Err(usage(format!(
            "--min-pct must be in [0, 1], got {}",
            a.min_pct
        )));
    }
    if !(a.min_logfc.is_finite() && a.min_logfc >= 0.0) {
        return Err(usage(format!(
            "--min-logfc must be a number >= 0, got {}",
            a.min_logfc
        )));
    }
    if a.max_cells_per_group == Some(0) {
        return Err(usage("--max-cells-per-group must be >= 1"));
    }
    let tie = a.tie_correct == "true";
    let only_pos = a.only_pos == "true";
    let scanpy_lfc = a.logfc_method == "scanpy";
    let holm = a.p_adjust == "holm";
    let method = a.p_adjust.as_str();
    if a.min_cells == 0 {
        return Err(usage("--min-cells must be >= 1"));
    }
    if a.test == "pseudobulk" && a.sample.is_none() {
        return Err(usage("pseudobulk needs --sample COL"));
    }
    let engine = if a.test == "wilcoxon" {
        None
    } else {
        let rscript = a
            .rscript
            .clone()
            .or_else(|| std::env::var_os("CELLMARKERS_RSCRIPT").map(PathBuf::from))
            .unwrap_or_else(|| PathBuf::from("Rscript"));
        Some(probe_r(&rscript, &a.test)?)
    };

    // ---- store (read only) ----------------------------------------------------------------------
    let store =
        Zarr::open(&a.input).map_err(|e| usage(format!("open {}: {e}", a.input.display())))?;
    let ad: AnnData<Zarr> =
        AnnData::open(store).map_err(|e| usage(format!("open AnnData: {e}")))?;
    let n = ad.n_obs();
    let g = ad.n_vars();
    if n == 0 || g == 0 {
        return Err(usage("the store has no cells or no genes"));
    }
    v.medium(format_args!("{g} genes, {n} cells, groupby {}, test {}", a.groupby, a.test));
    v.medium(format_args!("seed = {}", a.seed));
    let obs = ad.read_obs().context("read obs")?;
    let var = ad.read_var().context("read var")?;
    let gene_names = ad.var_names().into_vec();
    let gene_ids: Vec<String> = match str_column(&var, "gene_ids") {
        Some(ids) => ids
            .into_iter()
            .zip(&gene_names)
            .map(|(id, nm)| id.unwrap_or_else(|| nm.clone()))
            .collect(),
        None => gene_names.clone(),
    };
    let obs_cols: Vec<String> = obs
        .get_column_names()
        .iter()
        .map(|s| s.to_string())
        .collect();
    let mut warnings: Vec<String> = Vec::new();
    let meta = match &a.metadata {
        Some(p) => Some(load_metadata(
            p,
            &ad.obs_names().into_vec(),
            &obs_cols,
            &mut warnings,
        )?),
        None => None,
    };
    let labels = column(&a.groupby, &obs, meta.as_ref()).ok_or_else(|| {
        usage(format!(
            "column '{}' not found in obs or metadata of {}",
            a.groupby,
            a.input.display()
        ))
    })?;
    v.lap("read store and labels");
    if meta.as_ref().is_some_and(|m| m.get(&a.groupby).is_some()) {
        check_cardinality(&a.groupby, &labels)?;
    } else if matches!(
        obs.column(&a.groupby)?.dtype(),
        DataType::Float32 | DataType::Float64
    ) {
        return Err(usage(format!(
            "obs column '{}' is numeric-continuous; --groupby must be categorical",
            a.groupby
        )));
    }
    let counts = if a.test == "pseudobulk" {
        let elem = ad
            .layers()
            .get("counts")
            .ok_or_else(|| usage("pseudobulk needs layers/counts; the store has no raw counts"))?;
        let data = elem
            .lock()
            .as_mut()
            .context("layers/counts missing")?
            .data()
            .context("read layers/counts")?;
        let c = read_csr(data, "layers/counts").map_err(|e| usage(format!("{e:#}")))?;
        if c.nrows() != n || c.ncols() != g {
            return Err(usage("layers/counts shape does not match n_obs x n_vars"));
        }
        Some(c)
    } else {
        None
    };
    let sample_col: Option<Cow<[Option<String>]>> = match &a.sample {
        Some(name) if a.test == "pseudobulk" => {
            let vals = column(name, &obs, meta.as_ref()).ok_or_else(|| {
                usage(format!(
                    "column '{name}' not found in obs or metadata of {}",
                    a.input.display()
                ))
            })?;
            if meta.as_ref().is_some_and(|m| m.get(name).is_some()) {
                check_cardinality(name, &vals)?;
            }
            Some(vals)
        }
        _ => None,
    };
    let x = {
        let mut guard = ad.get_x().lock();
        let data = guard
            .as_mut()
            .context("X missing")?
            .data()
            .context("read X")?;
        read_csr(data, "X").map_err(|e| usage(format!("{e:#}")))?
    };
    if x.nrows() != n || x.ncols() != g {
        return Err(usage("X shape does not match n_obs x n_vars"));
    }

    let mut groups: Vec<String> = labels.iter().flatten().cloned().collect();
    groups.sort();
    groups.dedup();
    if groups.iter().all(|s| s.parse::<i64>().is_ok()) {
        groups.sort_by_key(|s| s.parse::<i64>().unwrap_or(0));
    }
    let gidx: HashMap<String, usize> = groups
        .iter()
        .enumerate()
        .map(|(i, s)| (s.clone(), i))
        .collect();
    let codes: Vec<u32> = labels
        .iter()
        .map(|l| l.as_ref().map_or(NONE, |s| gidx[s] as u32))
        .collect();
    let mut cells_per_group = vec![0usize; groups.len()];
    for &c in &codes {
        if c != NONE {
            cells_per_group[c as usize] += 1;
        }
    }

    let contrasts: Vec<Contrast> = if a.contrast.is_empty() {
        (0..groups.len())
            .map(|i| Contrast::new(vec![i], None, None, &groups))
            .collect()
    } else {
        a.contrast
            .iter()
            .map(|raw| parse_contrast(raw, &groups, &gidx, &a.groupby))
            .collect::<Result<_>>()?
    };

    // Within subsets: column present, rule 5 for metadata, ids present. Each column is read once.
    let mut subset_vals: HashMap<&str, Cow<[Option<String>]>> = HashMap::new();
    for ct in &contrasts {
        let Some((col, ids)) = &ct.within else {
            continue;
        };
        if !subset_vals.contains_key(col.as_str()) {
            let vals = column(col, &obs, meta.as_ref()).ok_or_else(|| {
                usage(format!(
                    "contrast \"{}\": column \"{col}\" not found in obs or metadata",
                    ct.name
                ))
            })?;
            if meta.as_ref().is_some_and(|m| m.get(col).is_some()) {
                check_cardinality(col, &vals)?;
            }
            subset_vals.insert(col.as_str(), vals);
        }
        let vals = &subset_vals[col.as_str()];
        if let Some(id) = ids
            .iter()
            .find(|id| !vals.iter().any(|v| v.as_deref() == Some(id.as_str())))
        {
            return Err(usage(format!(
                "contrast \"{}\": id \"{id}\" not found in column \"{col}\"",
                ct.name
            )));
        }
    }

    // NA warnings, once per metadata column that the run uses (groupby or a within column).
    if let Some(m) = &meta {
        let mut used: Vec<&str> = Vec::new();
        let within_cols = contrasts
            .iter()
            .filter_map(|c| c.within.as_ref().map(|(col, _)| col.as_str()));
        for name in std::iter::once(a.groupby.as_str()).chain(within_cols) {
            if m.get(name).is_some() && !used.contains(&name) {
                used.push(name);
                let na = m.na(name);
                if na > 0 {
                    warnings.push(format!(
                        "metadata column \"{name}\": {na} cells have an empty value (NA); they are left out of the groups and subsets that use it"
                    ));
                }
            }
        }
    }

    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(a.threads.max(1))
        .build()?;
    let (ptr, mut ent) = to_csc(&x, g)?;
    let detected: Vec<u32> = if a.test == "mast" {
        let (xi, _, xv) = x.csr_data();
        (0..n)
            .map(|r| xv[xi[r]..xi[r + 1]].iter().filter(|&&v| v > 0.0).count() as u32)
            .collect()
    } else {
        Vec::new()
    };
    drop(x);
    let nnz = ent.len();
    pool.install(|| {
        let mut rest: &mut [(f32, u32)] = &mut ent;
        let mut parts: Vec<&mut [(f32, u32)]> = Vec::with_capacity(g);
        for j in 0..g {
            let (head, tail) = std::mem::take(&mut rest).split_at_mut(ptr[j + 1] - ptr[j]);
            parts.push(head);
            rest = tail;
        }
        parts
            .par_iter_mut()
            .for_each(|s| s.sort_unstable_by(|p, q| p.0.total_cmp(&q.0).then(p.1.cmp(&q.1))));
    });
    let zero_fraction = 1.0 - nnz as f64 / (n as f64 * g as f64);

    // ---- outputs --------------------------------------------------------------------------------
    let tsv_path = a.output.clone();
    let csv_path = a.output.with_extension("csv");
    let mut tsv = BufWriter::new(
        std::fs::File::create(&tsv_path)
            .with_context(|| format!("create {}", tsv_path.display()))?,
    );
    let mut csv = BufWriter::new(
        std::fs::File::create(&csv_path)
            .with_context(|| format!("create {}", csv_path.display()))?,
    );
    write_line(&mut tsv, &HEADER.map(String::from), false)?;
    write_line(&mut csv, &HEADER.map(String::from), true)?;

    let mut genes_tested = Map::new();
    let mut significant = Map::new();
    let mut contrast_cells = Map::new();
    let mut downsampled = Map::new();
    let mut rows_total = 0usize;
    let mut p_underflow = 0usize;
    let mut failed_total = 0usize;
    let mut pb_diag = Map::new();
    let mut designs: BTreeSet<&'static str> = BTreeSet::new();

    for (ci, ct) in contrasts.iter().enumerate() {
        let mut in_a = vec![false; groups.len()];
        for &k in &ct.a {
            in_a[k] = true;
        }
        let in_b: Vec<bool> = match &ct.b {
            Some(b) => {
                let mut v = vec![false; groups.len()];
                for &k in b {
                    v[k] = true;
                }
                v
            }
            None => in_a.iter().map(|&x| !x).collect(),
        };
        let mut side = vec![0u8; n];
        for (c, &code) in codes.iter().enumerate() {
            if code != NONE {
                let k = code as usize;
                side[c] = if in_a[k] {
                    1
                } else if in_b[k] {
                    2
                } else {
                    0
                };
            }
        }
        if let Some((col, ids)) = &ct.within {
            let vals = &subset_vals[col.as_str()];
            let keep: HashSet<&str> = ids.iter().map(String::as_str).collect();
            for (s, v) in side.iter_mut().zip(vals.iter()) {
                if !v.as_deref().is_some_and(|x| keep.contains(x)) {
                    *s = 0;
                }
            }
        }
        let count = |s: &[u8], w: u8| s.iter().filter(|&&v| v == w).count();
        let (from_a, from_b) = (count(&side, 1), count(&side, 2));
        if let Some(cap) = a.max_cells_per_group {
            let mut rng = ChaCha8Rng::seed_from_u64(mix(a.seed, ci as u64));
            downsample(&mut side, 1, cap, &mut rng);
            downsample(&mut side, 2, cap, &mut rng);
        }
        let (na, nb) = (count(&side, 1), count(&side, 2));
        if na == 0 || nb == 0 {
            return Err(usage(format!(
                "contrast \"{}\": a side has no cells",
                ct.name
            )));
        }
        if (from_a, from_b) != (na, nb) {
            downsampled.insert(
                ct.name.clone(),
                json!({"a": [from_a, na], "b": [from_b, nb]}),
            );
            for (s, from, to) in [("a", from_a, na), ("b", from_b, nb)] {
                if from != to {
                    warnings.push(format!("contrast \"{}\": side {s} downsampled from {from} to {to} cells (--max-cells-per-group)", ct.name));
                }
            }
        }
        for (s, cnt) in [("a", na), ("b", nb)] {
            if cnt < 20 {
                warnings.push(format!(
                    "contrast \"{}\": side {s} has {cnt} cells; the normal approximation is rough, read the p-values of this side as a ranking",
                    ct.name
                ));
            }
        }
        let share_a = na as f64 / (na + nb) as f64;
        for (s, share) in [("a", share_a), ("b", 1.0 - share_a)] {
            if share >= 0.9 {
                warnings.push(format!(
                    "contrast \"{}\": side {s} holds {:.0} % of the cells of the contrast; the other side is too small to give a sharp test",
                    ct.name,
                    share * 100.0
                ));
            }
        }
        contrast_cells.insert(ct.name.clone(), json!({"a": na, "b": nb}));

        let pb = match &sample_col {
            Some(vals) => Some(pb_profiles(&ct.name, &side, vals, a.min_cells, &a.design, &mut warnings)?),
            None => None,
        };
        if let Some(p) = &pb {
            pb_diag.insert(ct.name.clone(), p.diag.clone());
            designs.insert(p.design);
        }
        let ctx = Ctx {
            side: &side,
            na,
            nb,
            tie,
            scanpy_lfc,
            min_pct: a.min_pct,
            min_logfc: a.min_logfc,
            only_pos,
        };
        let mut stats: Vec<Stat> = pool.install(|| {
            (0..g)
                .into_par_iter()
                .map(|j| gene_stat(&ent[ptr[j]..ptr[j + 1]], &ctx))
                .collect()
        });
        if let Some(eng) = &engine {
            let tested: Vec<usize> = (0..g).filter(|&j| stats[j].tested).collect();
            if !tested.is_empty() {
                let tmp = TmpDir::new()?;
                let threads = a.threads.max(1).to_string();
                let rows = match (&pb, &counts) {
                    (Some(p), Some(c)) => {
                        export_pseudobulk(tmp.path(), &tested, c, p, g)?;
                        run_r(eng, "pseudobulk.R", PSEUDOBULK_R, &tmp, &[threads, p.design.to_string()])
                    }
                    _ => {
                        export_mast(tmp.path(), &tested, &ent, &ptr, &side, &detected)?;
                        run_r(eng, "mast.R", MAST_R, &tmp, &[threads])
                    }
                }
                .with_context(|| format!("contrast \"{}\"", ct.name))?;
                if rows.len() != tested.len() {
                    bail!("contrast \"{}\": R returned {} rows for {} genes", ct.name, rows.len(), tested.len());
                }
                for (&j, &(p, absz, failed)) in tested.iter().zip(&rows) {
                    let s = &mut stats[j];
                    s.p = p;
                    s.z = if s.lfc > 0.0 { absz } else if s.lfc < 0.0 { -absz } else { 0.0 };
                    failed_total += failed as usize;
                }
            }
        }

        let mut by_p: Vec<usize> = (0..g).filter(|&j| stats[j].tested).collect();
        by_p.sort_by(|&x, &y| {
            stats[x]
                .p
                .total_cmp(&stats[y].p)
                .then(stats[y].z.abs().total_cmp(&stats[x].z.abs()))
                .then(x.cmp(&y))
        });
        let mut padj = vec![f64::NAN; g];
        adjust(&by_p, &stats, g, holm, &mut padj);
        let mut order = by_p;
        let score = marker_score(&order, &stats, &padj);
        order.sort_by(|&x, &y| {
            // scored rows first by score, then the other tested rows; both by z descending
            score[y]
                .is_finite()
                .cmp(&score[x].is_finite())
                .then(if score[x].is_finite() && score[y].is_finite() {
                    score[y].total_cmp(&score[x])
                } else {
                    std::cmp::Ordering::Equal
                })
                .then(stats[y].z.total_cmp(&stats[x].z))
                .then(x.cmp(&y))
        });

        let n_sig = order.iter().filter(|&&j| padj[j] < 0.05).count();
        p_underflow += order.iter().filter(|&&j| stats[j].p == 0.0).count();
        genes_tested.insert(ct.name.clone(), json!(order.len()));
        significant.insert(ct.name.clone(), json!(n_sig));
        if order.is_empty() {
            warnings.push(format!(
                "contrast \"{}\": no gene is tested; check --min-pct and --min-logfc",
                ct.name
            ));
        }

        let untested: Vec<usize> = if a.write_all {
            (0..g)
                .filter(|&j| !stats[j].tested && stats[j].ca + stats[j].cb > 0)
                .collect()
        } else {
            Vec::new()
        };
        let emit = |j: usize,
                    tsv: &mut BufWriter<std::fs::File>,
                    csv: &mut BufWriter<std::fs::File>|
         -> Result<()> {
            let s = &stats[j];
            let (z, p, pa) = if s.tested {
                (fnum(s.z), fnum(s.p), fnum(padj[j]))
            } else {
                (String::new(), String::new(), String::new())
            };
            let sc = if score[j].is_finite() { fnum(score[j]) } else { String::new() };
            let cells = [
                ct.name.clone(),
                ct.a_name.clone(),
                ct.b_name.clone(),
                gene_names[j].clone(),
                gene_ids[j].clone(),
                na.to_string(),
                nb.to_string(),
                fnum(s.pa),
                fnum(s.pb),
                fnum(s.ma),
                fnum(s.mb),
                fnum(s.lfc),
                z,
                p,
                pa,
                sc,
                s.tested.to_string(),
                method.to_string(),
                ct.within_label.clone(),
            ];
            write_line(tsv, &cells, false)?;
            write_line(csv, &cells, true)?;
            Ok(())
        };
        for &j in &order {
            emit(j, &mut tsv, &mut csv)?;
        }
        for &j in &untested {
            emit(j, &mut tsv, &mut csv)?;
        }
        rows_total += order.len() + untested.len();
        eprintln!(
            "cellMarkers: {} tested {} of {} genes ({} cells, {} vs {})",
            ct.name,
            order.len(),
            g,
            na + nb,
            na,
            nb
        );
    }
    tsv.flush()?;
    v.lap("tests and write tables");
    csv.flush()?;

    if a.write_all && rows_total > 1_000_000 {
        warnings.push(format!("--write-all wrote {rows_total} rows; above 1e6 rows the tables are large, consider a higher --min-pct"));
    }
    let mut dec = Decisions::new("cellMarkers", "markers");
    dec.diagnostic("seed", a.seed);
    dec.count("cells", n);
    dec.count("groups", groups.len());
    dec.count("contrasts", contrasts.len());
    dec.count("rows", rows_total);
    dec.count("genes_tested", Value::Object(genes_tested));
    dec.count("significant", Value::Object(significant));
    dec.count(
        "cells_per_group",
        Value::Object(
            groups
                .iter()
                .zip(&cells_per_group)
                .map(|(k, &v)| (k.clone(), json!(v)))
                .collect(),
        ),
    );
    dec.count("contrast_cells", Value::Object(contrast_cells));
    for w in warnings {
        dec.warn(w);
    }
    let rule = if holm {
        format!("Holm step-down over all {g} genes of the store; untested genes count as p = 1")
    } else {
        format!("Benjamini-Hochberg over all {g} genes of the store; untested genes count as p = 1")
    };
    let test_diag = match &engine {
        None => json!(a.test),
        Some(eng) => {
            let mut m = json!({"name": a.test, "r": eng.r, "package": eng.package, "version": eng.version, "failed_genes": failed_total});
            if a.test == "mast" {
                m["model"] = json!("~group+cdr");
                m["rule"] = json!("MAST hurdle LRT on the group coefficient (2 d.f.); a gene whose fit did not converge gets p = 1");
            } else {
                let label = match designs.iter().collect::<Vec<_>>()[..] {
                    [d] => format!("~{d}"),
                    _ => "mixed".to_string(),
                };
                m["sample"] = json!(a.sample);
                m["min_cells"] = json!(a.min_cells);
                m["design"] = json!(label);
                m["rule"] = json!("edgeR QL F-test on the group coefficient of sample sums (TMM over all store genes); a gene whose p is not finite gets p = 1");
            }
            m
        }
    };
    dec.diagnostic("test", test_diag);
    if !pb_diag.is_empty() {
        dec.diagnostic("pseudobulk", Value::Object(pb_diag));
    }
    dec.diagnostic("tie_correct", tie);
    dec.diagnostic("logfc_method", a.logfc_method.as_str());
    dec.diagnostic("p_adjust", method);
    dec.diagnostic("p_adjust_rule", rule);
    dec.diagnostic("p_caveat", if a.test == "pseudobulk" { PB_CAVEAT } else { CAVEAT });
    dec.diagnostic(
        "score_rule",
        "per contrast over genes with p_adj < 0.05: minmax((minmax(-log10 p_adj) * 3 + minmax(|log2fc|) * 7) * pct_a * (1 - pct_b)); empty elsewhere",
    );
    dec.diagnostic("genes_in_store", g);
    dec.diagnostic("groupby", a.groupby.as_str());
    if let Some(m) = &meta {
        dec.diagnostic(
            "metadata",
            json!({
                "path": m.path.to_string_lossy(),
                "rows": m.rows,
                "columns": m.names,
                "na": Value::Object(m.names.iter().map(|c| (c.clone(), json!(m.na(c)))).collect::<Map<String, Value>>()),
            }),
        );
    }
    dec.diagnostic("min_pct", a.min_pct);
    dec.diagnostic("min_logfc", a.min_logfc);
    dec.diagnostic("only_pos", only_pos);
    dec.diagnostic("write_all", a.write_all);
    dec.diagnostic("max_cells_per_group", a.max_cells_per_group);
    dec.diagnostic("zero_fraction", zero_fraction);
    dec.diagnostic("p_underflow", p_underflow);
    dec.diagnostic("downsampled", Value::Object(downsampled));
    dec.diagnostic(
        "table_tsv",
        std::path::absolute(&tsv_path)?
            .to_string_lossy()
            .into_owned(),
    );
    dec.diagnostic(
        "table_csv",
        std::path::absolute(&csv_path)?
            .to_string_lossy()
            .into_owned(),
    );
    let side_path = dec.write(&tsv_path.with_extension("zarr"))?;
    eprintln!(
        "cellMarkers: wrote {} rows to {} and {} ({})",
        rows_total,
        tsv_path.display(),
        csv_path.display(),
        side_path.display()
    );
    v.medium(format_args!("{rows_total} rows"));
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn contrast_escapes_keep_separators_inside_labels() {
        let parts = split_raw(r"a\,b,c:rest", ':');
        assert_eq!(parts, vec![r"a\,b,c", "rest"]);
        let labels: Vec<String> = split_raw(parts[0], ',').into_iter().map(unescape).collect();
        assert_eq!(labels, vec!["a,b", "c"]);
        assert_eq!(unescape(r"x\:y\\z"), r"x:y\z");
    }

    #[test]
    fn marker_score_scales_each_term_and_skips_non_significant() {
        let mk = |lfc: f64| Stat { ca: 10, cb: 10, pa: 0.9, pb: 0.1, ma: 1.0, mb: 0.0, lfc, z: 1.0, p: 0.0, tested: true };
        let st = vec![mk(3.0), mk(3.0), mk(0.1), mk(0.0)];
        let padj = vec![1e-10, 1e-3, 1e-10, 0.5];
        let s = marker_score(&[0, 1, 2, 3], &st, &padj);
        assert!((s[0] - 1.0).abs() < 1e-12);
        assert!((s[1] - (5.67 - 2.43) / (8.1 - 2.43)).abs() < 1e-12);
        assert_eq!(s[2], 0.0);
        assert!(s[3].is_nan());
        let constant = marker_score(&[0, 1], &st[..2], &[1e-5, 1e-5]);
        assert_eq!(constant, vec![0.0, 0.0]);
    }

    #[test]
    fn fnum_uses_exponent_below_1e4() {
        assert_eq!(fnum(0.0), "0");
        assert_eq!(fnum(1.5e-300), "1.5e-300");
        assert_eq!(fnum(0.25), "0.25");
        assert_eq!(fnum(-2.0), "-2");
    }

    #[test]
    fn bh_and_holm_match_the_formulas() {
        let st = vec![
            Stat {
                p: 0.01,
                tested: true,
                ..Stat::default()
            },
            Stat {
                p: 0.04,
                tested: true,
                ..Stat::default()
            },
            Stat {
                p: 0.03,
                tested: true,
                ..Stat::default()
            },
        ];
        let order = vec![0, 2, 1];
        let mut out = vec![0.0; 3];
        adjust(&order, &st, 10, false, &mut out);
        assert!(
            (out[0] - 0.1).abs() < 1e-12
                && (out[2] - 0.4 / 3.0).abs() < 1e-12
                && (out[1] - 0.4 / 3.0).abs() < 1e-12
        );
        adjust(&order, &st, 10, true, &mut out);
        assert!(
            (out[0] - 0.1).abs() < 1e-12
                && (out[2] - 0.27).abs() < 1e-12
                && (out[1] - 0.32).abs() < 1e-12
        );
    }
}
