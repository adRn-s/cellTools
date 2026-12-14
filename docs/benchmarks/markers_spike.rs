// Throwaway prototype for docs/benchmarks/markers_spike.py (not a cellTools tool).
//
// One-vs-rest Wilcoxon rank-sum, log fold change and pct detected for every (cluster, gene) of a
// log-normalised cells x genes CSR matrix, in a single pass per gene: the nonzeros of one gene are
// sorted once, the zeros are one tied block at the bottom, and every cluster's rank sum, nonzero
// count and sums fall out of the same pass. Cost is O(nnz log nnz_gene), independent of the number
// of clusters. `--pair A B` drops all other cells: that is the cluster A vs cluster B contrast.
//
// Assumes values >= 0 (log1p of non-negative counts), so zeros are the lowest tie block.
//
// Usage: markers_spike DIR OUT THREADS [--pair A B]
//   DIR: meta.txt ("n_cells n_genes n_clusters"), indptr.u64, indices.u32, data.f32, labels.u16
//   OUT: TSV, one row per (cluster, gene) with n1 > 0
use rayon::prelude::*;
use std::io::Write;
use std::time::Instant;

const EXCL: u16 = u16::MAX;

fn read_vec<T, const N: usize>(path: &str, f: impl Fn([u8; N]) -> T) -> Vec<T> {
    let b = std::fs::read(path).unwrap_or_else(|e| panic!("{path}: {e}"));
    b.chunks_exact(N).map(|c| f(c.try_into().unwrap())).collect()
}

#[derive(Clone, Default)]
struct Row {
    cnt1: u32,
    cnt2: u32,
    lfc_seurat: f64,
    lfc_scanpy: f64,
    z_sp: f64,
    z_r: f64,
}

/// Normal two-sided tail, p = erfc(|z| / sqrt 2).
fn p_two_sided(z: f64) -> f64 {
    libm::erfc(z.abs() / std::f64::consts::SQRT_2).min(1.0)
}

/// Stats of one gene for every group. `nz`: (value, group) of its nonzero cells (excluded cells
/// already dropped). `n`: cells in the test, `nk`: cells per group.
fn gene(nz: &mut [(f32, u16)], n: usize, nk: &[usize], out: &mut [Row]) {
    let k = nk.len();
    nz.sort_unstable_by(|a, b| a.0.total_cmp(&b.0));
    let c = nz.len();
    let zeros = n - c;
    let zf = zeros as f64;
    let mut rs = vec![0f64; k];
    let mut cnt = vec![0u32; k];
    let mut sx = vec![0f64; k];
    let mut se = vec![0f64; k];
    let mut t = zf * zf * zf - zf; // tie term of the zero block
    let mut i = 0;
    while i < c {
        let v = nz[i].0;
        let mut j = i;
        while j < c && nz[j].0 == v {
            j += 1;
        }
        let mid = ((zeros + i + 1) + (zeros + j)) as f64 / 2.0;
        let e = (v as f64).exp_m1();
        for &(_, g) in &nz[i..j] {
            let g = g as usize;
            rs[g] += mid;
            cnt[g] += 1;
            sx[g] += v as f64;
            se[g] += e;
        }
        let tc = (j - i) as f64;
        t += tc * tc * tc - tc;
        i = j;
    }
    let (tot_x, tot_e, tot_c) = (sx.iter().sum::<f64>(), se.iter().sum::<f64>(), c as u32);
    let nf = n as f64;
    for g in 0..k {
        if nk[g] == 0 || nk[g] == n {
            continue;
        }
        let n1 = nk[g] as f64;
        let n2 = nf - n1;
        let r = rs[g] + (nk[g] as u32 - cnt[g]) as f64 * (zf + 1.0) / 2.0;
        // scanpy: no tie correction, no continuity correction
        let z_sp = (r - n1 * (nf + 1.0) / 2.0) / (n1 * n2 * (nf + 1.0) / 12.0).sqrt();
        // R wilcox.test(exact = FALSE, correct = TRUE): tie-corrected variance, continuity 0.5
        let u = r - n1 * (n1 + 1.0) / 2.0;
        let d = u - n1 * n2 / 2.0;
        let var = n1 * n2 / 12.0 * ((nf + 1.0) - t / (nf * (nf - 1.0)));
        let z_r = if var > 0.0 { (d - 0.5 * d.signum()) / var.sqrt() } else { 0.0 };
        let (m1x, m2x) = (sx[g] / n1, (tot_x - sx[g]) / n2);
        let (m1e, m2e) = (se[g] / n1, (tot_e - se[g]) / n2);
        out[g] = Row {
            cnt1: cnt[g],
            cnt2: tot_c - cnt[g],
            lfc_seurat: (m1e + 1.0).log2() - (m2e + 1.0).log2(),
            lfc_scanpy: ((m1x.exp_m1() + 1e-9) / (m2x.exp_m1() + 1e-9)).log2(),
            z_sp: if z_sp.is_nan() { 0.0 } else { z_sp },
            z_r,
        };
    }
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let (dir, outp, threads) = (&a[1], &a[2], a[3].parse::<usize>().unwrap());
    let pair = a
        .iter()
        .position(|s| s == "--pair")
        .map(|p| (a[p + 1].parse::<u16>().unwrap(), a[p + 2].parse::<u16>().unwrap()));
    rayon::ThreadPoolBuilder::new().num_threads(threads).build_global().unwrap();

    let t0 = Instant::now();
    let meta = std::fs::read_to_string(format!("{dir}/meta.txt")).unwrap();
    let m: Vec<usize> = meta.split_whitespace().map(|s| s.parse().unwrap()).collect();
    let (nc, ng, k) = (m[0], m[1], m[2]);
    let indptr = read_vec::<u64, 8>(&format!("{dir}/indptr.u64"), u64::from_le_bytes);
    let indices = read_vec::<u32, 4>(&format!("{dir}/indices.u32"), u32::from_le_bytes);
    let data = read_vec::<f32, 4>(&format!("{dir}/data.f32"), f32::from_le_bytes);
    let mut labels = read_vec::<u16, 2>(&format!("{dir}/labels.u16"), u16::from_le_bytes);
    if let Some((x, y)) = pair {
        for l in labels.iter_mut() {
            if *l != x && *l != y {
                *l = EXCL;
            }
        }
    }
    let t_load = t0.elapsed().as_secs_f64();

    // CSR (cells x genes) -> CSC with the cell's group label next to each value.
    let t1 = Instant::now();
    let mut gptr = vec![0usize; ng + 1];
    for &j in &indices {
        gptr[j as usize + 1] += 1;
    }
    for j in 0..ng {
        gptr[j + 1] += gptr[j];
    }
    let mut fill = gptr.clone();
    let mut cval = vec![0f32; data.len()];
    let mut clab = vec![0u16; data.len()];
    for cell in 0..nc {
        for p in indptr[cell] as usize..indptr[cell + 1] as usize {
            let j = indices[p] as usize;
            cval[fill[j]] = data[p];
            clab[fill[j]] = labels[cell];
            fill[j] += 1;
        }
    }
    drop((indices, data));
    let mut nk = vec![0usize; k];
    for &l in &labels {
        if l != EXCL {
            nk[l as usize] += 1;
        }
    }
    let n: usize = nk.iter().sum();
    let t_csc = t1.elapsed().as_secs_f64();

    let t2 = Instant::now();
    let rows: Vec<Vec<Row>> = (0..ng)
        .into_par_iter()
        .map_init(Vec::new, |nz: &mut Vec<(f32, u16)>, j| {
            nz.clear();
            for p in gptr[j]..gptr[j + 1] {
                if clab[p] != EXCL {
                    nz.push((cval[p], clab[p]));
                }
            }
            let mut out = vec![Row::default(); k];
            gene(nz, n, &nk, &mut out);
            out
        })
        .collect();
    let t_cmp = t2.elapsed().as_secs_f64();

    let t3 = Instant::now();
    let mut w = std::io::BufWriter::new(std::fs::File::create(outp).unwrap());
    writeln!(w, "cluster\tgene\tn1\tn2\tpct1\tpct2\tlfc_seurat\tlfc_scanpy\tz_scanpy\tp_scanpy\tz_r\tp_r").unwrap();
    for (j, r) in rows.iter().enumerate() {
        for g in 0..k {
            if nk[g] == 0 || nk[g] == n {
                continue;
            }
            let (n1, n2) = (nk[g] as f64, (n - nk[g]) as f64);
            let x = &r[g];
            writeln!(
                w,
                "{g}\t{j}\t{}\t{}\t{:.6}\t{:.6}\t{:.6}\t{:.6}\t{:.6}\t{:.6e}\t{:.6}\t{:.6e}",
                nk[g],
                n - nk[g],
                x.cnt1 as f64 / n1,
                x.cnt2 as f64 / n2,
                x.lfc_seurat,
                x.lfc_scanpy,
                x.z_sp,
                p_two_sided(x.z_sp),
                x.z_r,
                p_two_sided(x.z_r)
            )
            .unwrap();
        }
    }
    eprintln!("load_s={t_load:.3} csc_s={t_csc:.3} compute_s={t_cmp:.3} write_s={:.3}", t3.elapsed().as_secs_f64());
}
