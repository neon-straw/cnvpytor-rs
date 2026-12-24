//! SciPy-compatible complete linkage and `fcluster(..., criterion="distance")`.

/// Row `i` of `Z`: `[left, right, distance, count]`.
pub type LinkRow = [f64; 4];

/// Build condensed distances in SciPy `squareform` order (upper triangle, row-major).
pub fn squareform_condensed(dist: &[f64], n: usize) -> Vec<f64> {
    let mut y = Vec::with_capacity(n * (n - 1) / 2);
    for i in 0..n {
        for j in (i + 1)..n {
            y.push(dist[i * n + j]);
        }
    }
    y
}

/// Reciprocal nearest neighbours for complete linkage. Keep the previous
/// neighbour on ties, as in SciPy's nearest-neighbour chain.
pub fn linkage_complete(condensed: &[f64], n: usize) -> Vec<LinkRow> {
    if n < 2 {
        return Vec::new();
    }
    let index = |i: usize, j: usize| {
        let (a, b) = (i.min(j), i.max(j));
        n * a - a * (a + 1) / 2 + b - a - 1
    };
    let mut d = condensed.to_vec();
    let mut active = vec![true; n];
    let mut chain = Vec::with_capacity(n);
    let mut merges = Vec::with_capacity(n - 1);
    for _ in 1..n {
        if chain.is_empty() {
            chain.push(active.iter().position(|&live| live).unwrap());
        }
        let (a, b, height) = loop {
            let x = *chain.last().unwrap();
            let previous = chain.iter().rev().nth(1).copied();
            let mut neighbor = previous;
            let mut best = previous.map_or(f64::INFINITY, |y| d[index(x, y)]);
            for (i, &live) in active.iter().enumerate() {
                if live && i != x && d[index(x, i)] < best {
                    best = d[index(x, i)];
                    neighbor = Some(i);
                }
            }
            let y = neighbor.expect("finite pairwise distances");
            if Some(y) == previous {
                chain.truncate(chain.len() - 2);
                break (x.min(y), x.max(y), best);
            }
            chain.push(y);
        };
        active[a] = false;
        merges.push((a, b, height));
        for (i, &live) in active.iter().enumerate() {
            if live && i != b {
                d[index(i, b)] = d[index(i, b)].max(d[index(i, a)]);
            }
        }
    }

    // Chains can discover disjoint pairs out of order. Assign node IDs
    // after stable sorting so equal-height merges keep their discovery order.
    merges.sort_by(|a, b| a.2.total_cmp(&b.2));
    let mut ids: Vec<_> = (0..n).collect();
    let mut sizes = vec![1; n];
    let mut z = Vec::with_capacity(n - 1);
    for (a, b, height) in merges {
        let (l, r) = (ids[a], ids[b]);
        sizes[b] += sizes[a];
        ids[b] = n + z.len();
        z.push([l.min(r) as f64, l.max(r) as f64, height, sizes[b] as f64]);
    }
    z
}

/// Complete linkage has monotone heights. SciPy numbers internal subtrees
/// before singleton children, even if a singleton has a smaller leaf ID.
pub fn fcluster_distance(z: &[LinkRow], n: usize, t: f64) -> Vec<usize> {
    if n < 2 {
        return vec![1; n];
    }
    let mut labels = vec![0; n];
    let mut next = 0;
    let mut stack = vec![(2 * n - 2, 0)];
    while let Some((node, mut label)) = stack.pop() {
        if label == 0 && (node < n || z[node - n][2] <= t) {
            next += 1;
            label = next;
        }
        if node < n {
            labels[node] = label;
            continue;
        }
        let row = z[node - n];
        let (l, r) = (row[0] as usize, row[1] as usize);
        if l < n && r >= n {
            stack.extend([(l, label), (r, label)]);
        } else {
            stack.extend([(r, label), (l, label)]);
        }
    }
    labels
}

/// Prepare distance matrix like P0: NaN/Inf -> `nanmax + 1`, diagonal 0.
pub fn prepare_distances(mut dist: Vec<f64>, n: usize) -> Vec<f64> {
    let tmax = dist
        .iter()
        .copied()
        .filter(|v| v.is_finite())
        .fold(f64::NEG_INFINITY, f64::max);
    let fill = tmax + 1.0;
    for v in &mut dist {
        if !v.is_finite() {
            *v = fill;
        }
    }
    for i in 0..n {
        dist[i * n + i] = 0.;
    }
    dist
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn scipy_label_order_and_equal_distance_merges() {
        let z = linkage_complete(&[10., 10., 1.], 3);
        assert_eq!(fcluster_distance(&z, 3, 2.), [2, 1, 1]);
        let z = linkage_complete(&[3., 2., 2., 1., 2., 3., 1., 2., 1., 4.], 5);
        assert_eq!(fcluster_distance(&z, 5, 2.64), [1, 2, 2, 3, 1]);
    }

    #[test]
    fn squareform_three_points() {
        let full = vec![0., 2., 3., 2., 0., 1., 3., 1., 0.];
        let y = squareform_condensed(&full, 3);
        assert_eq!(y, vec![2., 3., 1.]);
    }

    #[test]
    fn linkage_complete_three_symmetric() {
        let full = vec![0., 1., 1., 1., 0., 1., 1., 1., 0.];
        let y = squareform_condensed(&full, 3);
        let z = linkage_complete(&y, 3);
        assert_eq!(z.len(), 2);
        assert!((z[0][2] - 1.).abs() < 1e-12);
        assert!((z[1][2] - 1.).abs() < 1e-12);
    }

    #[test]
    fn linkage_lexicographic_tie_break() {
        let full = vec![0., 2., 2., 2., 0., 2., 2., 2., 0.];
        let z = linkage_complete(&squareform_condensed(&full, 3), 3);
        assert_eq!(z[0][0], 0.);
        assert_eq!(z[0][1], 1.);
    }

    #[test]
    fn linkage_equal_distance_prefers_lowest_index_pair() {
        let d = 1.0;
        let full = vec![0., d, d, d, 0., d, d, d, 0.];
        let z = linkage_complete(&squareform_condensed(&full, 3), 3);
        assert_eq!(z[0][0], 0.);
        assert_eq!(z[0][1], 1.);
    }

    #[test]
    fn fcluster_distance_two_clusters_at_cut() {
        let full = vec![0., 10., 10., 10., 0., 1., 10., 1., 0.];
        let z = linkage_complete(&squareform_condensed(&full, 3), 3);
        let t = z.last().unwrap()[2] * 0.66;
        let labels = fcluster_distance(&z, 3, t);
        assert_eq!(labels[1], labels[2]);
        assert_ne!(labels[0], labels[1]);
    }

    #[test]
    fn prepare_nan_matches_p0_fill() {
        let d = vec![0., f64::NAN, 2., f64::NAN, 0., 1., 2., 1., 0.];
        let out = prepare_distances(d, 3);
        assert_eq!(out[1], 3.);
        assert_eq!(out[3], 3.);
    }

    #[test]
    fn fast_distance2_style_log_metric() {
        let dist = super::super::model::fast_distance2(&[0.5, 0.5], &[0.25, 0.75]);
        assert_eq!(dist, (1_f64 + 1. / 0.75).ln());
    }
}
