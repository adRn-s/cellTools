//! cellDoublet-multiome-rs: combine the independent RNA and ATAC doublet calls of the same cells.
//!
//! Reads the `<stem>.doublet_scores.tsv` written by cellDoublet-rna-rs and cellDoublet-atac-rs (nothing is
//! recomputed, no other data is used), joins them on barcode and makes one call per cell:
//! `any` (flagged by either modality), `both` (flagged by both) or `rank` (top fraction of the mean
//! within-modality score rank). Optionally splits the RNA and/or ATAC store by that call.

use anndata::{AnnData, AnnDataOp, Backend};
use anndata_zarr::Zarr;
use anyhow::{bail, Context, Result};
use celltools_graph::doublet_io::{sidecar, write_subset};
use clap::{Parser, ValueEnum};
use celltools_graph::verbosity::{Level, Verbosity, VerbosityArg};
use std::collections::HashMap;
use std::io::Write;
use std::path::{Path, PathBuf};

#[derive(Copy, Clone, Debug, ValueEnum, PartialEq)]
enum Mode {
    /// Flagged by the RNA tool or the ATAC tool (each with its own threshold).
    Any,
    /// Flagged by both tools.
    Both,
    /// Top --expected-doublet-rate fraction of the mean within-modality score rank.
    Rank,
}

#[derive(Parser, Debug)]
#[command(
    name = "cellDoublet-multiome",
    about = "Combine cellDoublet-rna and cellDoublet-atac calls of the same cells",
    long_about = "Joins the <stem>.doublet_scores.tsv files of cellDoublet-rna and cellDoublet-atac on barcode and \
makes one doublet call per cell. Nothing is recomputed from counts and no downstream result is used.\n\n\
Writes the combined table to --output. With --rna-store / --atac-store (and the matching --rna-output / \
--atac-output) each store is split into <output> (kept cells) and <output stem>.doublets.zarr (removed cells), \
with obs doublet_score (mean within-modality rank) and predicted_doublet (the combined call). A cell that is \
missing or unscored in one modality is judged by the other alone."
)]
struct Args {
    #[arg(long, help = "<stem>.doublet_scores.tsv from cellDoublet-rna")]
    rna_scores: PathBuf,
    #[arg(long, help = "<stem>.doublet_scores.tsv from cellDoublet-atac")]
    atac_scores: PathBuf,
    #[arg(short, long, help = "combined per-cell table (tsv)")]
    output: PathBuf,
    #[arg(long, value_enum, default_value = "any")]
    mode: Mode,
    /// Top fraction flagged in `--mode rank`.
    #[arg(long, default_value_t = 0.06)]
    expected_doublet_rate: f64,
    #[arg(long, requires = "rna_output", help = "RNA store to split by the combined call")]
    rna_store: Option<PathBuf>,
    #[arg(long, requires = "rna_store")]
    rna_output: Option<PathBuf>,
    #[arg(long, requires = "atac_output", help = "ATAC store to split by the combined call")]
    atac_store: Option<PathBuf>,
    #[arg(long, requires = "atac_store")]
    atac_output: Option<PathBuf>,
    #[command(flatten)]
    verbose: VerbosityArg,
}

fn main() {
    if let Err(e) = run() {
        eprintln!("cellDoublet-multiome: {e:#}");
        std::process::exit(1);
    }
}

/// barcode -> (score, predicted); a NaN score means "not scored".
fn read_scores(path: &Path) -> Result<HashMap<String, (f64, bool)>> {
    let text = std::fs::read_to_string(path).with_context(|| path.display().to_string())?;
    let mut lines = text.lines();
    let head = lines.next().unwrap_or("");
    if head != "barcode\tdoublet_score\tpredicted_doublet" {
        bail!("{}: not a doublet_scores.tsv (header '{head}')", path.display());
    }
    let mut m = HashMap::new();
    for (ln, l) in lines.enumerate() {
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() != 3 {
            bail!("{}: line {} has {} fields", path.display(), ln + 2, f.len());
        }
        let s: f64 = f[1].parse().with_context(|| format!("{}: line {}", path.display(), ln + 2))?;
        if m.insert(f[0].to_string(), (s, f[2] == "true")).is_some() {
            bail!("{}: duplicate barcode {}", path.display(), f[0]);
        }
    }
    Ok(m)
}

/// Within-modality rank in (0, 1]; higher score, higher rank. NaN stays NaN.
fn ranks(scores: &[f64]) -> Vec<f64> {
    let mut idx: Vec<usize> = (0..scores.len()).filter(|&i| scores[i].is_finite()).collect();
    idx.sort_by(|&a, &b| scores[a].total_cmp(&scores[b]));
    let n = idx.len() as f64;
    let mut out = vec![f64::NAN; scores.len()];
    let mut s = 0;
    while s < idx.len() {
        let mut e = s;
        while e + 1 < idx.len() && scores[idx[e + 1]] == scores[idx[s]] {
            e += 1;
        }
        let r = ((s + e) as f64 / 2.0 + 1.0) / n; // average rank of a tie block
        for &i in &idx[s..=e] {
            out[i] = r;
        }
        s = e + 1;
    }
    out
}

fn run() -> Result<()> {
    let a = Args::parse();
    let v = Verbosity::new("cellDoublet-multiome", a.verbose.count);
    if !(a.expected_doublet_rate > 0.0 && a.expected_doublet_rate < 1.0) {
        bail!("--expected-doublet-rate must be in (0, 1) (got {})", a.expected_doublet_rate);
    }
    if v.enabled(Level::High) {
        v.high(format_args!("RNA scores {} bytes, ATAC scores {} bytes", std::fs::metadata(&a.rna_scores)?.len(), std::fs::metadata(&a.atac_scores)?.len()));
    }
    let (rna, atac) = (read_scores(&a.rna_scores)?, read_scores(&a.atac_scores)?);
    v.lap("read scores");
    let mut names: Vec<String> = rna.keys().chain(atac.keys().filter(|k| !rna.contains_key(*k))).cloned().collect();
    names.sort();
    let n = names.len();
    let get = |m: &HashMap<String, (f64, bool)>, b: &String| m.get(b).copied().unwrap_or((f64::NAN, false));
    let (rs, rf): (Vec<f64>, Vec<bool>) = names.iter().map(|b| get(&rna, b)).unzip();
    let (as_, af): (Vec<f64>, Vec<bool>) = names.iter().map(|b| get(&atac, b)).unzip();
    let (rr, ar) = (ranks(&rs), ranks(&as_));
    let both_scored = (0..n).filter(|&i| rs[i].is_finite() && as_[i].is_finite()).count();
    if both_scored == 0 {
        bail!("no barcode is scored in both tables ({} RNA, {} ATAC barcodes)", rna.len(), atac.len());
    }
    v.medium(format_args!("{n} barcodes, {both_scored} scored in both, mode {:?}", a.mode));
    let combined: Vec<f64> = (0..n)
        .map(|i| match (rr[i].is_finite(), ar[i].is_finite()) {
            (true, true) => (rr[i] + ar[i]) / 2.0,
            (true, false) => rr[i],
            (false, true) => ar[i],
            _ => f64::NAN,
        })
        .collect();
    let call: Vec<bool> = match a.mode {
        Mode::Any => (0..n).map(|i| rf[i] || af[i]).collect(),
        Mode::Both => (0..n).map(|i| rf[i] && af[i]).collect(),
        Mode::Rank => {
            let mut s: Vec<f64> = combined.iter().copied().filter(|x| x.is_finite()).collect();
            let m = (a.expected_doublet_rate * s.len() as f64).round() as usize;
            if m == 0 || m >= s.len() {
                bail!("--mode rank: rate {} of {} scored cells flags {m} cells", a.expected_doublet_rate, s.len());
            }
            s.sort_by(|x, y| y.total_cmp(x));
            let t = s[m];
            combined.iter().map(|&c| c.is_finite() && c > t).collect()
        }
    };

    let mut f = std::io::BufWriter::new(std::fs::File::create(&a.output).with_context(|| a.output.display().to_string())?);
    writeln!(f, "barcode\trna_score\tatac_score\trna_predicted\tatac_predicted\tcombined_rank\tpredicted_doublet")?;
    for i in 0..n {
        writeln!(f, "{}\t{}\t{}\t{}\t{}\t{}\t{}", names[i], rs[i], as_[i], rf[i], af[i], combined[i], call[i])?;
    }
    drop(f);
    v.lap("write combined table");
    let (nr, na, nb) = (rf.iter().filter(|&&x| x).count(), af.iter().filter(|&&x| x).count(), (0..n).filter(|&i| rf[i] && af[i]).count());
    eprintln!(
        "cellDoublet-multiome: {} barcodes ({} scored in both); RNA flags {}, ATAC flags {}, both {}; mode {:?} calls {} doublets",
        n,
        both_scored,
        nr,
        na,
        nb,
        a.mode,
        call.iter().filter(|&&x| x).count()
    );

    let by_name: HashMap<&str, usize> = names.iter().enumerate().map(|(i, b)| (b.as_str(), i)).collect();
    for (store, out) in [(&a.rna_store, &a.rna_output), (&a.atac_store, &a.atac_output)] {
        if let (Some(store), Some(out)) = (store, out) {
            split_store(store, out, &by_name, &combined, &call)?;
        }
    }
    Ok(())
}

fn split_store(store: &Path, out: &Path, by_name: &HashMap<&str, usize>, combined: &[f64], call: &[bool]) -> Result<()> {
    let doublets_out = sidecar(out, "doublets.zarr");
    if [out, doublets_out.as_path()].contains(&store) {
        bail!("{} must differ from the output stores", store.display());
    }
    let ad: AnnData<Zarr> = AnnData::open(Zarr::open(store).with_context(|| store.display().to_string())?)?;
    let obs_names = ad.obs_names().into_vec();
    let score: Vec<f64> = obs_names.iter().map(|b| by_name.get(b.as_str()).map_or(f64::NAN, |&i| combined[i])).collect();
    let pred: Vec<bool> = obs_names.iter().map(|b| by_name.get(b.as_str()).is_some_and(|&i| call[i])).collect();
    let unknown = obs_names.iter().filter(|b| !by_name.contains_key(b.as_str())).count();
    if unknown > 0 {
        eprintln!("cellDoublet-multiome: warning: {unknown} cells of {} are in neither score table and are kept", store.display());
    }
    let kept: Vec<usize> = (0..obs_names.len()).filter(|&i| !pred[i]).collect();
    let removed: Vec<usize> = (0..obs_names.len()).filter(|&i| pred[i]).collect();
    write_subset(&ad, &kept, out, &score, &pred)?;
    write_subset(&ad, &removed, &doublets_out, &score, &pred)?;
    eprintln!("cellDoublet-multiome: {}: {} kept, {} removed", store.display(), kept.len(), removed.len());
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::ranks;

    #[test]
    fn ranks_are_in_unit_interval_with_tie_averaging() {
        let r = ranks(&[0.1, 0.3, f64::NAN, 0.3, 0.9]);
        assert_eq!(r[0], 0.25);
        assert_eq!(r[1], 0.625);
        assert_eq!(r[3], 0.625);
        assert_eq!(r[4], 1.0);
        assert!(r[2].is_nan());
    }
}
