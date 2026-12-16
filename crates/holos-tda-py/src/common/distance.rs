//! Bulk buffer decoding and condensed distance conversion.

use holos_tda::{DistanceMatrix, SparseDistanceMatrix};

pub(crate) fn decode_floats(
    bytes: &[u8],
    len: usize,
    label: &str,
) -> Result<Vec<f64>, holos_tda::Error> {
    validate_float_buffer(bytes, len, label)?;
    Ok(bytes
        .chunks_exact(8)
        .map(|chunk| f64::from_ne_bytes(chunk.try_into().expect("8-byte chunk")))
        .collect())
}

fn validate_float_buffer(bytes: &[u8], len: usize, label: &str) -> Result<(), holos_tda::Error> {
    let expected = len.checked_mul(8).ok_or_else(|| {
        holos_tda::Error::InvalidInput(format!("{label} byte length overflows usize"))
    })?;
    if bytes.len() != expected {
        return Err(holos_tda::Error::InvalidInput(format!(
            "{label} buffer length {} does not match {len} float64 values",
            bytes.len()
        )));
    }
    Ok(())
}

pub(crate) fn point_distances(
    bytes: &[u8],
    n: usize,
    d: usize,
) -> holos_tda::Result<DistanceMatrix> {
    DistanceMatrix::from_flat_points(&decode_points(bytes, n, d)?, d)
}

pub(crate) fn decode_points(
    bytes: &[u8],
    n: usize,
    d: usize,
) -> Result<Vec<f64>, holos_tda::Error> {
    if n > 0 && d == 0 {
        return Err(holos_tda::Error::InvalidInput(
            "points must have at least one coordinate".into(),
        ));
    }
    let len = n.checked_mul(d).ok_or_else(|| {
        holos_tda::Error::InvalidInput("point cloud shape overflows usize".into())
    })?;
    decode_floats(bytes, len, "point")
}

pub(crate) fn square_view(
    bytes: &[u8],
    size: usize,
) -> holos_tda::Result<impl Fn(usize, usize) -> f64 + Copy + '_> {
    let len = size.checked_mul(size).ok_or_else(|| {
        holos_tda::Error::InvalidInput("square matrix shape overflows usize".into())
    })?;
    validate_float_buffer(bytes, len, "square distance")?;
    Ok(move |row, column| {
        let start = (row * size + column) * 8;
        f64::from_ne_bytes(bytes[start..start + 8].try_into().expect("8-byte chunk"))
    })
}

pub(crate) fn condensed_vertices(len: usize) -> holos_tda::Result<usize> {
    let n = (1 + 8 * len as u128).isqrt().div_ceil(2);
    if n * (n - 1) / 2 != len as u128 {
        return Err(holos_tda::Error::InvalidInput(format!(
            "condensed length {len} is not n(n-1)/2 for any n"
        )));
    }
    Ok(n as usize)
}

pub(crate) fn decode_condensed(bytes: &[u8], len: usize) -> holos_tda::Result<DistanceMatrix> {
    validate_float_buffer(bytes, len, "condensed distance")?;
    let n = condensed_vertices(len)?;
    // SciPy packs upper rows. The Rust distance matrix stores lower rows.
    let mut lower = vec![0.0; len];
    let mut values = bytes.chunks_exact(8).enumerate();
    for i in 0..n {
        for j in i + 1..n {
            let (position, chunk) = values.next().expect("triangular length matches buffer");
            let value = f64::from_ne_bytes(chunk.try_into().expect("8-byte chunk"));
            if value.is_nan() || value < 0.0 {
                return Err(holos_tda::Error::InvalidDistance(format!(
                    "condensed index {position} for pair ({i}, {j}) has distance {value}"
                )));
            }
            lower[j * (j - 1) / 2 + i] = value;
        }
    }
    DistanceMatrix::from_condensed(lower)
}

pub(crate) fn decode_triplets(
    bytes: &[u8],
    len: usize,
) -> holos_tda::Result<impl Iterator<Item = (usize, usize, f64)> + Clone + '_> {
    let plane_bytes = len.checked_mul(8).ok_or_else(|| {
        holos_tda::Error::InvalidInput("sparse triplet length overflows usize".into())
    })?;
    let expected = plane_bytes.checked_mul(3).ok_or_else(|| {
        holos_tda::Error::InvalidInput("sparse triplet byte length overflows usize".into())
    })?;
    if bytes.len() != expected {
        return Err(holos_tda::Error::InvalidInput(format!(
            "sparse triplet buffer length {} does not match {len} triplets",
            bytes.len()
        )));
    }
    let (rows, rest) = bytes.split_at(plane_bytes);
    let (cols, values) = rest.split_at(plane_bytes);
    let [rows, cols] = [rows, cols].map(|bytes| {
        bytes
            .chunks_exact(8)
            .map(|chunk| i64::from_ne_bytes(chunk.try_into().expect("8-byte chunk")))
    });
    let labels = rows.zip(cols);
    // The immutable bytes keep the checked labels valid for both passes.
    for raw in labels.clone().flat_map(|(u, v)| [u, v]) {
        usize::try_from(raw).map_err(|_| {
            let reason = if raw < 0 {
                "must be non-negative"
            } else {
                "exceeds usize"
            };
            holos_tda::Error::InvalidInput(format!("vertex index {reason}, got {raw}"))
        })?;
    }
    Ok(labels.zip(values.chunks_exact(8)).map(|((i, j), value)| {
        let distance = f64::from_ne_bytes(value.try_into().expect("8-byte chunk"));
        (i as usize, j as usize, distance)
    }))
}

pub(crate) fn condensed_graph(
    data: &[u8],
    len: usize,
    scale: f64,
) -> holos_tda::Result<SparseDistanceMatrix> {
    decode_condensed(data, len)?.to_sparse_at(scale)
}

pub(crate) fn sparse_graph(
    n: usize,
    triplets: &[u8],
    num_triplets: usize,
) -> holos_tda::Result<SparseDistanceMatrix> {
    SparseDistanceMatrix::from_triplet_iter(n, decode_triplets(triplets, num_triplets)?)
}
