//! The exact contraction of a product of tensors over `GF(p)`: dense arrays, labels summed in pairs, contracted
//! pair by pair (the pair whose result is smallest first; disconnected parts by outer products), a label repeated
//! inside one factor traced first. No floating point, no symbolic step: every entry is a residue.
//! `index_model::values::evaluate` (brute force over all summed components) is the independent check on small
//! networks (tests); on every class the second implementation checks it (rung C).

use std::collections::BTreeMap;

use crate::exact::PrimeField;
use crate::index_model::Label;

/// A dense array over `GF(p)`, row-major (last axis fastest).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Arr {
    /// The shape.
    pub dims: Vec<usize>,
    /// The entries.
    pub data: Vec<u64>,
}

impl Arr {
    /// A scalar.
    pub fn scalar(x: u64) -> Self {
        Self {
            dims: Vec::new(),
            data: vec![x],
        }
    }

    /// Zeros of a shape.
    pub fn zeros(dims: &[usize]) -> Self {
        Self {
            dims: dims.to_vec(),
            data: vec![0; dims.iter().product()],
        }
    }

    /// The flat offset of an index.
    pub fn offset(&self, index: &[usize]) -> usize {
        index.iter().zip(&self.dims).fold(0, |acc, (i, n)| acc * n + i)
    }

    /// The entry at an index.
    pub fn get(&self, index: &[usize]) -> u64 {
        self.data[self.offset(index)]
    }

    /// Whether every entry is zero.
    pub fn is_zero(&self) -> bool {
        self.data.iter().all(|x| *x == 0)
    }

    /// The array with its axes permuted: axis `k` of the result is axis `perm[k]` of `self`.
    pub fn permute(&self, perm: &[usize]) -> Self {
        let n = self.dims.len();
        if perm.iter().enumerate().all(|(k, p)| k == *p) {
            return self.clone();
        }
        let dims: Vec<usize> = perm.iter().map(|p| self.dims[*p]).collect();
        // strides of self
        let mut strides = vec![1usize; n];
        for k in (0..n.saturating_sub(1)).rev() {
            strides[k] = strides[k + 1] * self.dims[k + 1];
        }
        let pstrides: Vec<usize> = perm.iter().map(|p| strides[*p]).collect();
        let total = self.data.len();
        let mut data = Vec::with_capacity(total);
        let mut index = vec![0usize; n];
        let mut src = 0usize;
        for _ in 0..total {
            data.push(self.data[src]);
            for k in (0..n).rev() {
                index[k] += 1;
                src += pstrides[k];
                if index[k] < dims[k] {
                    break;
                }
                src -= pstrides[k] * dims[k];
                index[k] = 0;
            }
        }
        Self { dims, data }
    }
}

/// A tensor with its labels (one per axis).
#[derive(Clone, Debug)]
struct Lt {
    labels: Vec<Label>,
    arr: Arr,
}

fn matmul(field: &PrimeField, a: &[u64], b: &[u64], m: usize, k: usize, n: usize) -> Vec<u64> {
    // (m x k) . (k x n), sums of products accumulated in u128 and reduced once
    let p = u128::from(field.p());
    let mut out = vec![0u64; m * n];
    let mut acc = vec![0u128; n];
    for i in 0..m {
        acc.iter_mut().for_each(|x| *x = 0);
        for l in 0..k {
            let x = a[i * k + l];
            if x == 0 {
                continue;
            }
            let x = u128::from(x);
            let row = &b[l * n..(l + 1) * n];
            for (j, y) in row.iter().enumerate() {
                acc[j] += x * u128::from(*y);
            }
            if l % 64 == 63 {
                acc.iter_mut().for_each(|v| *v %= p);
            }
        }
        for j in 0..n {
            out[i * n + j] = (acc[j] % p) as u64;
        }
    }
    out
}

/// Traces the axes of a tensor that carry the same label (a label repeated inside one factor).
fn self_trace(field: &PrimeField, t: Lt) -> Result<Lt, String> {
    let mut seen: BTreeMap<Label, usize> = BTreeMap::new();
    let mut pair = None;
    for (k, l) in t.labels.iter().enumerate() {
        if let Some(j) = seen.insert(*l, k) {
            pair = Some((j, k));
            break;
        }
    }
    let Some((a, b)) = pair else { return Ok(t) };
    if t.arr.dims[a] != t.arr.dims[b] {
        return Err(format!("label {} joins axes of dimensions {} and {}", t.labels[a], t.arr.dims[a], t.arr.dims[b]));
    }
    let n = t.labels.len();
    let rest: Vec<usize> = (0..n).filter(|k| *k != a && *k != b).collect();
    let mut perm = rest.clone();
    perm.push(a);
    perm.push(b);
    let p = t.arr.permute(&perm);
    let d = t.arr.dims[a];
    let outer: usize = rest.iter().map(|k| t.arr.dims[*k]).product();
    let mut data = vec![0u64; outer];
    for (o, x) in data.iter_mut().enumerate() {
        let mut s = 0u64;
        for i in 0..d {
            s = field.add(s, p.data[o * d * d + i * d + i]);
        }
        *x = s;
    }
    let next = Lt {
        labels: rest.iter().map(|k| t.labels[*k]).collect(),
        arr: Arr {
            dims: rest.iter().map(|k| t.arr.dims[*k]).collect(),
            data,
        },
    };
    self_trace(field, next)
}

fn contract_pair(field: &PrimeField, x: &Lt, y: &Lt) -> Result<Lt, String> {
    let shared: Vec<Label> = x.labels.iter().filter(|l| y.labels.contains(l)).copied().collect();
    let fx: Vec<usize> = (0..x.labels.len()).filter(|k| !shared.contains(&x.labels[*k])).collect();
    let fy: Vec<usize> = (0..y.labels.len()).filter(|k| !shared.contains(&y.labels[*k])).collect();
    let sx: Vec<usize> = shared.iter().map(|l| x.labels.iter().position(|m| m == l).expect("shared")).collect();
    let sy: Vec<usize> = shared.iter().map(|l| y.labels.iter().position(|m| m == l).expect("shared")).collect();
    for (a, b) in sx.iter().zip(&sy) {
        if x.arr.dims[*a] != y.arr.dims[*b] {
            return Err(format!("label {} joins dimensions {} and {}", x.labels[*a], x.arr.dims[*a], y.arr.dims[*b]));
        }
    }
    let mut px = fx.clone();
    px.extend(&sx);
    let mut py = sy.clone();
    py.extend(&fy);
    let ax = x.arr.permute(&px);
    let ay = y.arr.permute(&py);
    let m: usize = fx.iter().map(|k| x.arr.dims[*k]).product();
    let k: usize = sx.iter().map(|k| x.arr.dims[*k]).product();
    let n: usize = fy.iter().map(|k| y.arr.dims[*k]).product();
    let data = matmul(field, &ax.data, &ay.data, m, k, n);
    let mut labels: Vec<Label> = fx.iter().map(|k| x.labels[*k]).collect();
    labels.extend(fy.iter().map(|k| y.labels[*k]));
    let mut dims: Vec<usize> = fx.iter().map(|k| x.arr.dims[*k]).collect();
    dims.extend(fy.iter().map(|k| y.arr.dims[*k]));
    Ok(Lt {
        labels,
        arr: Arr { dims, data },
    })
}

/// The contraction of `factors` (each an array with one label per axis) over every label not in `open`, the result
/// indexed by `open` in that order. Every summed label must occur exactly twice in the product and every open label
/// exactly once (else an error naming it); dimensions must agree.
pub fn contract(field: &PrimeField, factors: Vec<(Arr, Vec<Label>)>, open: &[Label]) -> Result<Arr, String> {
    let mut count: BTreeMap<Label, usize> = BTreeMap::new();
    for (arr, labels) in &factors {
        if arr.dims.len() != labels.len() {
            return Err(format!("a factor of rank {} with {} labels", arr.dims.len(), labels.len()));
        }
        for l in labels {
            *count.entry(*l).or_insert(0) += 1;
        }
    }
    for (l, c) in &count {
        let is_open = open.contains(l);
        if (is_open && *c != 1) || (!is_open && *c != 2) {
            return Err(format!("label {l} occurs {c} times ({} label)", if is_open { "open" } else { "summed" }));
        }
    }
    for l in open {
        if !count.contains_key(l) {
            return Err(format!("open label {l} absent from the product"));
        }
    }
    let mut ts: Vec<Lt> = Vec::with_capacity(factors.len());
    for (arr, labels) in factors {
        ts.push(self_trace(field, Lt { labels, arr })?);
    }
    if ts.is_empty() {
        ts.push(Lt {
            labels: Vec::new(),
            arr: Arr::scalar(1),
        });
    }
    while ts.len() > 1 {
        // the connected pair with the smallest result; else the two smallest tensors (outer product)
        let mut best: Option<(usize, usize, usize)> = None;
        for i in 0..ts.len() {
            for j in i + 1..ts.len() {
                let shares = ts[i].labels.iter().any(|l| ts[j].labels.contains(l));
                if !shares {
                    continue;
                }
                let size: usize = ts[i]
                    .labels
                    .iter()
                    .zip(&ts[i].arr.dims)
                    .chain(ts[j].labels.iter().zip(&ts[j].arr.dims))
                    .filter(|(l, _)| !(ts[i].labels.contains(l) && ts[j].labels.contains(l)))
                    .map(|(_, d)| *d)
                    .product();
                if best.is_none_or(|(_, _, s)| size < s) {
                    best = Some((i, j, size));
                }
            }
        }
        let (i, j) = match best {
            Some((i, j, _)) => (i, j),
            None => {
                let mut order: Vec<usize> = (0..ts.len()).collect();
                order.sort_by_key(|k| ts[*k].arr.data.len());
                (order[0].min(order[1]), order[0].max(order[1]))
            }
        };
        let y = ts.remove(j);
        let x = ts.remove(i);
        ts.push(contract_pair(field, &x, &y)?);
    }
    let t = ts.pop().expect("one tensor");
    let perm: Vec<usize> = open
        .iter()
        .map(|l| t.labels.iter().position(|m| m == l).expect("every open label left"))
        .collect();
    Ok(t.arr.permute(&perm))
}
