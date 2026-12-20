//! Small gradient-boosted classifier (logistic loss, depth-limited regression trees on quantile bins) for
//! `cellDoublet-rna-rs --score classifier`: separates simulated doublets from observed cells on per-cell features.
//! Out-of-fold predictions only, so a cell is never scored by a model that saw its own label.

use rand::seq::SliceRandom;
use rand::SeedableRng;
use rand_chacha::ChaCha8Rng;
use rayon::prelude::*;

const BINS: usize = 32;

pub struct Params {
    pub trees: usize,
    pub depth: usize,
    pub learning_rate: f64,
    pub min_leaf: usize,
    pub folds: usize,
    pub seed: u64,
}

impl Default for Params {
    fn default() -> Self {
        Params {
            trees: 100,
            depth: 3,
            learning_rate: 0.1,
            min_leaf: 20,
            folds: 3,
            seed: 0,
        }
    }
}

enum Node {
    Leaf(f64),
    Split {
        feat: usize,
        bin: u8,
        left: usize,
        right: usize,
    },
}

struct Tree(Vec<Node>);

impl Tree {
    fn predict(&self, row: &[u8]) -> f64 {
        let mut i = 0;
        loop {
            match &self.0[i] {
                Node::Leaf(v) => return *v,
                Node::Split {
                    feat,
                    bin,
                    left,
                    right,
                } => i = if row[*feat] <= *bin { *left } else { *right },
            }
        }
    }
}

/// Quantile bin edges per feature (`BINS - 1` upper edges), from the whole matrix.
fn bin_edges(x: &[f32], n: usize, d: usize) -> Vec<Vec<f32>> {
    (0..d)
        .map(|f| {
            let mut col: Vec<f32> = (0..n).map(|i| x[i * d + f]).collect();
            col.sort_by(|a, b| a.total_cmp(b));
            let mut e: Vec<f32> = (1..BINS).map(|b| col[(b * n / BINS).min(n - 1)]).collect();
            e.dedup();
            e
        })
        .collect()
}

fn bin_row(row: &[f32], edges: &[Vec<f32>]) -> Vec<u8> {
    row.iter()
        .zip(edges)
        .map(|(&v, e)| e.partition_point(|&t| t < v) as u8)
        .collect()
}

#[allow(clippy::too_many_arguments)]
fn grow(
    bins: &[u8],
    d: usize,
    rows: &[usize],
    grad: &[f64],
    hess: &[f64],
    p: &Params,
    nodes: &mut Vec<Node>,
    depth: usize,
) -> usize {
    let (g, h): (f64, f64) = rows
        .iter()
        .fold((0.0, 0.0), |a, &i| (a.0 + grad[i], a.1 + hess[i]));
    let leaf = -g / (h + 1.0);
    let me = nodes.len();
    nodes.push(Node::Leaf(leaf));
    if depth >= p.depth || rows.len() < 2 * p.min_leaf {
        return me;
    }
    // best split by the second-order gain over the per-feature bin histograms
    let mut best: Option<(f64, usize, u8)> = None;
    for f in 0..d {
        let mut hg = [0f64; BINS];
        let mut hh = [0f64; BINS];
        let mut hn = [0usize; BINS];
        for &i in rows {
            let b = bins[i * d + f] as usize;
            hg[b] += grad[i];
            hh[b] += hess[i];
            hn[b] += 1;
        }
        let (mut gl, mut hl, mut nl) = (0.0, 0.0, 0usize);
        for b in 0..BINS - 1 {
            gl += hg[b];
            hl += hh[b];
            nl += hn[b];
            let nr = rows.len() - nl;
            if nl < p.min_leaf || nr < p.min_leaf {
                continue;
            }
            let (gr, hr) = (g - gl, h - hl);
            let gain = gl * gl / (hl + 1.0) + gr * gr / (hr + 1.0) - g * g / (h + 1.0);
            if best.is_none_or(|(bg, _, _)| gain > bg) {
                best = Some((gain, f, b as u8));
            }
        }
    }
    let Some((gain, feat, bin)) = best else {
        return me;
    };
    if gain <= 1e-9 {
        return me;
    }
    let (l, r): (Vec<usize>, Vec<usize>) = rows.iter().partition(|&&i| bins[i * d + feat] <= bin);
    let left = grow(bins, d, &l, grad, hess, p, nodes, depth + 1);
    let right = grow(bins, d, &r, grad, hess, p, nodes, depth + 1);
    nodes[me] = Node::Split {
        feat,
        bin,
        left,
        right,
    };
    me
}

fn fit(bins: &[u8], d: usize, rows: &[usize], y: &[bool], p: &Params) -> (f64, Vec<Tree>) {
    let pos = rows.iter().filter(|&&i| y[i]).count() as f64 / rows.len() as f64;
    let base = (pos / (1.0 - pos)).ln();
    let mut f = vec![base; y.len()];
    let mut grad = vec![0f64; y.len()];
    let mut hess = vec![0f64; y.len()];
    let mut trees = Vec::with_capacity(p.trees);
    for _ in 0..p.trees {
        for &i in rows {
            let pr = 1.0 / (1.0 + (-f[i]).exp());
            grad[i] = pr - f64::from(y[i]);
            hess[i] = (pr * (1.0 - pr)).max(1e-6);
        }
        let mut nodes = Vec::new();
        grow(bins, d, rows, &grad, &hess, p, &mut nodes, 0);
        let t = Tree(nodes);
        for &i in rows {
            f[i] += p.learning_rate * t.predict(&bins[i * d..(i + 1) * d]);
        }
        trees.push(t);
    }
    (base, trees)
}

/// Out-of-fold probability of `y = true` for every row of the row-major `n x d` matrix `x`.
/// Rows are assigned to `folds` random folds; each fold is predicted by a model trained on the others.
/// Rows with `exclude[i]` are scored like any other but never used for training.
pub fn out_of_fold(x: &[f32], d: usize, y: &[bool], exclude: &[bool], p: &Params, threads: usize) -> Vec<f64> {
    let n = y.len();
    assert_eq!(x.len(), n * d);
    let edges = bin_edges(x, n, d);
    let bins: Vec<u8> = (0..n)
        .flat_map(|i| bin_row(&x[i * d..(i + 1) * d], &edges))
        .collect();
    let mut order: Vec<usize> = (0..n).collect();
    order.shuffle(&mut ChaCha8Rng::seed_from_u64(p.seed));
    let fold_of: Vec<usize> = {
        let mut v = vec![0; n];
        for (r, &i) in order.iter().enumerate() {
            v[i] = r % p.folds;
        }
        v
    };
    let run = || {
        (0..p.folds)
            .into_par_iter()
            .map(|k| {
                let train: Vec<usize> = (0..n).filter(|&i| fold_of[i] != k && !exclude[i]).collect();
                let (base, trees) = fit(&bins, d, &train, y, p);
                (0..n)
                    .filter(|&i| fold_of[i] == k)
                    .map(|i| {
                        let row = &bins[i * d..(i + 1) * d];
                        let f = base
                            + p.learning_rate * trees.iter().map(|t| t.predict(row)).sum::<f64>();
                        (i, 1.0 / (1.0 + (-f).exp()))
                    })
                    .collect::<Vec<_>>()
            })
            .collect::<Vec<_>>()
    };
    let parts = match rayon::ThreadPoolBuilder::new()
        .num_threads(threads.max(1))
        .build()
    {
        Ok(pool) => pool.install(run),
        Err(_) => run(),
    };
    let mut out = vec![0f64; n];
    for part in parts {
        for (i, pr) in part {
            out[i] = pr;
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn learns_an_interaction_out_of_fold() {
        // label = (a > 0) xor (b > 0): a linear model cannot, depth-3 trees can; c is noise
        let mut rng = ChaCha8Rng::seed_from_u64(1);
        let n = 1200;
        let mut x = Vec::new();
        let mut y = Vec::new();
        for _ in 0..n {
            use rand::Rng;
            let (a, b, c): (f32, f32, f32) = (
                rng.random_range(-1.0..1.0),
                rng.random_range(-1.0..1.0),
                rng.random_range(-1.0..1.0),
            );
            x.extend([a, b, c]);
            y.push((a > 0.0) ^ (b > 0.0));
        }
        let p = Params::default();
        let none = vec![false; n];
        let pr = out_of_fold(&x, 3, &y, &none, &p, 2);
        let acc = pr.iter().zip(&y).filter(|(&q, &t)| (q > 0.5) == t).count() as f64 / n as f64;
        assert!(acc > 0.9, "out-of-fold accuracy {acc}");
        assert_eq!(
            pr,
            out_of_fold(&x, 3, &y, &none, &p, 4),
            "same seed, same result at any thread count"
        );
    }

    #[test]
    fn excluded_rows_do_not_train() {
        // flipping the labels of excluded rows must not change any score: they are scored, never fitted
        let mut rng = ChaCha8Rng::seed_from_u64(2);
        let n = 600;
        let mut x = Vec::new();
        let mut y = Vec::new();
        for _ in 0..n {
            use rand::Rng;
            let a: f32 = rng.random_range(-1.0..1.0);
            x.push(a);
            y.push(a > 0.0);
        }
        let exclude: Vec<bool> = (0..n).map(|i| i % 5 == 0).collect();
        let flipped: Vec<bool> = y.iter().enumerate().map(|(i, &t)| if exclude[i] { !t } else { t }).collect();
        let p = Params::default();
        let a = out_of_fold(&x, 1, &y, &exclude, &p, 2);
        assert_eq!(a, out_of_fold(&x, 1, &flipped, &exclude, &p, 2));
        assert_ne!(a, out_of_fold(&x, 1, &flipped, &vec![false; n], &p, 2));
    }
}
