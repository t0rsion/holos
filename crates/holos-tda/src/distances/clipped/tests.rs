use super::{LowerTriangle, Selection};

fn select(values: &[f64]) -> Selection {
    let mut selection = Selection::new(1.0);
    for &value in values {
        selection.push(value);
    }
    selection
}

#[test]
fn chunk_boundaries_preserve_every_position() {
    let input: Vec<_> = (0..256)
        .map(|i| if i % 5 == 3 { 3.0 } else { (i as f64) / 256.0 })
        .collect();
    for start in 0..=64 {
        for len in 0..=130 {
            let end = start + len;
            let mut combined = select(&input[..start]);
            combined.append(select(&input[start..end])).unwrap();
            let expected = select(&input[..end]);
            assert_eq!(combined.count, expected.count);
            assert_eq!(combined.bits, expected.bits, "offset {start}, length {len}");
            assert_eq!(combined.weights, expected.weights);
        }
    }
}

#[test]
fn packed_weights_match_triangles_with_absent_edges() {
    let high = f64::from_bits(1.0f64.to_bits() + 1);
    let low = f64::from_bits(1.0f64.to_bits() - 1);
    let palette = [-0.0, 0.0, f64::from_bits(1), low, 1.0, high, f64::INFINITY];
    for n in [1, 2, 11, 64, 65, 128, 191] {
        let pairs = n * (n - 1) / 2;
        let input: Vec<_> = palette.into_iter().cycle().take(pairs).collect();
        let packed = select(&input).finish().unwrap();
        let dense = crate::DistanceMatrix::from_condensed(input).unwrap();
        let expected = dense.to_sparse_at(1.0).unwrap();
        for cutoff in [f64::NAN, -1.0, 0.0, low, 1.0, f64::INFINITY] {
            let count = packed.edges_at(cutoff).count();
            assert_eq!(packed.count_edges_at(cutoff), count);
            assert_eq!(
                dense.edges_at(cutoff).filter(|&(_, _, d)| d <= 1.0).count(),
                count
            );
        }
        let graph = packed.graph_at(1.0).unwrap();
        assert_eq!(n, graph.len());
        assert_eq!(
            graph.edges().collect::<Vec<_>>(),
            expected.edges().collect::<Vec<_>>()
        );
        for i in 0..n {
            for j in 0..n {
                assert_eq!(packed.get(i, j).to_bits(), expected.get(i, j).to_bits());
            }
        }
        let restored = packed.into_dense().unwrap();
        for i in 0..n {
            for j in 0..n {
                assert_eq!(restored.get(i, j).to_bits(), expected.get(i, j).to_bits());
            }
        }
    }
}

#[test]
fn distance_errors_keep_the_original_index() {
    for bad in [f64::NAN, -1.0, f64::NEG_INFINITY] {
        let mut input = vec![2.0; 300];
        input[4] = 0.5;
        input[156] = bad;
        input[159] = -2.0;
        let mut selected = select(&input[..57]);
        selected.append(select(&input[57..])).unwrap();
        let actual = selected.finish().err().unwrap();
        let expected = crate::DistanceMatrix::from_condensed(input).unwrap_err();
        assert_eq!(actual.to_string(), expected.to_string());
    }
}
