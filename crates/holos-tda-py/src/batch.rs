//! Point clouds share a thread budget.

use holos_tda::{Bar, RipsParams, rips_persistence_flat_points};
use pyo3::exceptions::{PyMemoryError, PyOverflowError, PyRuntimeError, PyValueError};
use pyo3::prelude::*;
use pyo3::pybacked::PyBackedBytes;
use pyo3::types::{PyByteArray, PyBytes};
use rayon::prelude::*;
use rayon::{ThreadPool, ThreadPoolBuilder};

use crate::common::{decode_points, to_err};

pub(crate) type Block = (PyBackedBytes, usize, usize);
type Cloud<'a> = (&'a [u8], usize, usize);

/// A block holds one or more clouds of the same shape, or one empty cloud.
fn split_blocks(blocks: &[Block]) -> PyResult<Vec<Cloud<'_>>> {
    let mut clouds = Vec::with_capacity(blocks.len());
    for (bytes, n, d) in blocks {
        let stride = n.checked_mul(*d).and_then(|len| len.checked_mul(8));
        match stride {
            Some(size) if size != 0 && !bytes.is_empty() && bytes.len() % size == 0 => {
                clouds.extend(bytes.chunks_exact(size).map(|part| (part, *n, *d)));
            }
            Some(0) if bytes.is_empty() => clouds.push((&[], *n, *d)),
            _ => return Err(PyValueError::new_err("invalid point batch buffer length")),
        }
    }
    Ok(clouds)
}

#[pyfunction]
pub(crate) fn rips_points_batch(
    batches: &Bound<'_, PyAny>,
    options: RipsOptions,
    write: &Bound<'_, PyAny>,
) -> PyResult<Vec<u8>> {
    let py = batches.py();
    let params = batch_params(options, rips_persistence_flat_points)?;
    let mut rows = 0usize;
    let mut offsets = rows.to_ne_bytes().to_vec();
    visit_batches(batches, params, |clouds, start, _, params, pool| {
        let diagrams =
            py.detach(|| solve_block(clouds, start, params, pool, rips_persistence_flat_points))?;
        let first = rows;
        rows = append_offsets(&mut offsets, rows, diagrams.iter().map(|d| d.bars.len()))?;
        let stride = size_of::<[f64; 3]>();
        let size = buffer_size(rows, stride)? - first * stride;
        let bars = PyBytes::new_with(py, size, |data| {
            let slots = data.chunks_exact_mut(stride);
            for (row, bar) in slots.zip(diagrams.into_iter().flat_map(|d| d.bars)) {
                for (slot, value) in row.chunks_exact_mut(8).zip(bar_fields(bar)) {
                    slot.copy_from_slice(&value.to_ne_bytes());
                }
            }
            Ok(())
        })?;
        write.call1((bars,))?;
        Ok(())
    })?;
    Ok(offsets)
}

fn write_longest(mut bars: Vec<Bar>, dim: usize, row: &mut [u8]) {
    let k = row.len() / size_of::<f64>();
    bars.retain(|bar| bar.dim == dim && !bar.is_essential());
    let descending = |a: &Bar, b: &Bar| (b.death - b.birth).total_cmp(&(a.death - a.birth));
    if bars.len() > k {
        // Equal lengths give identical entries. This output carries no row indices.
        bars.select_nth_unstable_by(k, descending);
        bars.truncate(k);
    }
    bars.sort_unstable_by(descending);
    for (slot, bar) in row.chunks_exact_mut(8).zip(bars) {
        slot.copy_from_slice(&(bar.death - bar.birth).to_ne_bytes());
    }
}

type RipsOptions = (usize, Option<f64>, u32, usize);

fn buffer_size(count: usize, stride: usize) -> PyResult<usize> {
    count
        .checked_mul(stride)
        .filter(|&n| n <= isize::MAX as usize)
        .ok_or_else(batch_overflow)
}

#[pyfunction]
#[pyo3(signature = (batches, count, k, options))]
pub(crate) fn rips_lifetimes<'py>(
    py: Python<'py>,
    batches: &Bound<'py, PyAny>,
    count: Option<usize>,
    k: usize,
    options: RipsOptions,
) -> PyResult<Bound<'py, PyByteArray>> {
    if k == 0 {
        return Err(PyValueError::new_err("k must be a positive integer"));
    }
    let stride = k.checked_mul(size_of::<f64>()).ok_or_else(batch_overflow)?;
    let params = batch_params(options, rips_persistence_flat_points)?;
    let Some(count) = count else {
        return grow_lifetimes(batches, stride, params);
    };
    let size = buffer_size(count, stride)?;
    // PyByteArray zeroes every slot before the initializer runs.
    PyByteArray::new_with(py, size, |data| {
        let mismatch = || PyValueError::new_err("cloud count does not match the batch size");
        let actual = visit_batches(batches, params, |clouds, start, end, params, pool| {
            if end > count {
                return Err(mismatch());
            }
            let rows = &mut data[start * stride..end * stride];
            py.detach(|| write_rows(clouds, start, rows, stride, params, pool))
        })?;
        if actual != count {
            return Err(mismatch());
        }
        Ok(())
    })
}

fn grow_lifetimes<'py>(
    batches: &Bound<'py, PyAny>,
    stride: usize,
    params: RipsParams,
) -> PyResult<Bound<'py, PyByteArray>> {
    let py = batches.py();
    let mut data = PyByteArray::new(py, &[]);
    visit_batches(batches, params, |clouds, start, end, params, pool| {
        let len = buffer_size(end, stride)? - start * stride;
        let chunk = PyByteArray::new_with(py, len, |rows| {
            py.detach(|| write_rows(clouds, start, rows, stride, params, pool))
        })?;
        if start == 0 {
            data = chunk;
        } else {
            data.call_method1("extend", (chunk,))?;
        }
        Ok(())
    })?;
    Ok(data)
}

fn visit_batches(
    batches: &Bound<'_, PyAny>,
    mut params: RipsParams,
    mut visit: impl FnMut(&[Cloud<'_>], usize, usize, &RipsParams, Option<&ThreadPool>) -> PyResult<()>,
) -> PyResult<usize> {
    let mut pool = None;
    let mut start = 0usize;
    for batch in batches.try_iter()? {
        let blocks: Vec<Block> = batch?.extract()?;
        let clouds = split_blocks(&blocks)?;
        if start == 0 {
            // The first block includes one cloud per worker if available.
            pool = batches
                .py()
                .detach(|| assign_workers(&mut params, clouds.len()))?;
        }
        let end = start.checked_add(clouds.len()).ok_or_else(batch_overflow)?;
        visit(&clouds, start, end, &params, pool.as_ref())?;
        start = end;
    }
    Ok(start)
}

fn write_rows(
    clouds: &[Cloud<'_>],
    start: usize,
    rows: &mut [u8],
    stride: usize,
    params: &RipsParams,
    pool: Option<&ThreadPool>,
) -> PyResult<()> {
    let write = |(i, row): (usize, &mut [u8])| {
        let diagram = solve_cloud(clouds[i], start + i, params, rips_persistence_flat_points)?;
        write_longest(diagram.bars, params.max_dim, row);
        Ok(())
    };
    let Some(pool) = pool else {
        return rows
            .chunks_exact_mut(stride)
            .enumerate()
            .try_for_each(write);
    };
    pool.install(|| {
        rows.par_chunks_exact_mut(stride)
            .enumerate()
            .map(write)
            .find_first(Result::is_err)
            .unwrap_or(Ok(()))
    })
}

pub(crate) fn solve_clouds<T: Send>(
    blocks: &[Block],
    max_dim: usize,
    threshold: Option<f64>,
    modulus: u32,
    threads: usize,
    solve: impl Fn(&[f64], usize, &RipsParams) -> holos_tda::Result<T> + Sync,
) -> PyResult<Vec<T>> {
    let clouds = split_blocks(blocks)?;
    let mut params = batch_params((max_dim, threshold, modulus, threads), &solve)?;
    let pool = assign_workers(&mut params, clouds.len())?;
    solve_block(&clouds, 0, &params, pool.as_ref(), solve)
}

fn solve_block<T: Send>(
    clouds: &[Cloud<'_>],
    start: usize,
    params: &RipsParams,
    pool: Option<&ThreadPool>,
    solve: impl Fn(&[f64], usize, &RipsParams) -> holos_tda::Result<T> + Sync,
) -> PyResult<Vec<T>> {
    let reduce = |i: usize| solve_cloud(clouds[i], start + i, params, &solve);
    let indices = 0..clouds.len();
    let Some(pool) = pool else {
        return indices.map(reduce).collect();
    };
    // Preserve input order when more than one cloud fails.
    pool.install(|| indices.into_par_iter().map(reduce).collect::<Vec<_>>())
        .into_iter()
        .collect()
}

fn assign_workers(params: &mut RipsParams, count: usize) -> PyResult<Option<ThreadPool>> {
    let workers = params.threads.min(count);
    if workers <= 1 {
        return Ok(None);
    }
    params.threads = 1;
    ThreadPoolBuilder::new()
        .num_threads(workers)
        .build()
        .map(Some)
        .map_err(|e| PyRuntimeError::new_err(e.to_string()))
}

fn batch_params<T>(
    (dim, threshold, modulus, threads): RipsOptions,
    solve: impl FnOnce(&[f64], usize, &RipsParams) -> holos_tda::Result<T>,
) -> PyResult<RipsParams> {
    let mut params = RipsParams::new(dim).with_modulus(modulus);
    params.threshold = threshold;
    // Validate options before allocating output or pulling a block.
    solve(&[], 0, &params).map_err(to_err)?;
    params.threads = threads;
    Ok(params)
}

fn solve_cloud<T>(
    (bytes, n, d): Cloud<'_>,
    index: usize,
    params: &RipsParams,
    solve: impl FnOnce(&[f64], usize, &RipsParams) -> holos_tda::Result<T>,
) -> PyResult<T> {
    decode_points(bytes, n, d)
        .and_then(|points| solve(&points, d, params))
        .map_err(|e| PyValueError::new_err(format!("cloud {index}: {e}")))
}

fn bar_fields(bar: Bar) -> [f64; 3] {
    [bar.dim as f64, bar.birth, bar.death]
}

pub(crate) fn push_bar(bars: &mut Vec<u8>, bar: Bar) {
    for value in bar_fields(bar) {
        bars.extend_from_slice(&value.to_ne_bytes());
    }
}

fn batch_overflow() -> PyErr {
    PyOverflowError::new_err("the packed diagram batch is too large")
}

pub(crate) fn row_buffer<T>(rows: usize) -> PyResult<Vec<u8>> {
    let mut bytes = Vec::new();
    reserve_rows::<T>(&mut bytes, rows)?;
    Ok(bytes)
}

fn reserve_rows<T>(bytes: &mut Vec<u8>, rows: usize) -> PyResult<()> {
    let len = buffer_size(rows, size_of::<T>())?;
    bytes
        .try_reserve(len)
        .map_err(|e| PyMemoryError::new_err(e.to_string()))
}

pub(crate) fn packed_offsets(
    counts: impl ExactSizeIterator<Item = usize>,
) -> PyResult<(usize, Vec<u8>)> {
    let mut offsets = 0usize.to_ne_bytes().to_vec();
    let rows = append_offsets(&mut offsets, 0, counts)?;
    Ok((rows, offsets))
}

fn append_offsets(
    offsets: &mut Vec<u8>,
    mut rows: usize,
    counts: impl ExactSizeIterator<Item = usize>,
) -> PyResult<usize> {
    reserve_rows::<usize>(offsets, counts.len())?;
    for count in counts {
        rows = rows.checked_add(count).ok_or_else(batch_overflow)?;
        offsets.extend_from_slice(&rows.to_ne_bytes());
    }
    Ok(rows)
}
