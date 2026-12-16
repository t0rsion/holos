use std::path::Path;

#[cfg(feature = "cli")]
use crate::distances::clipped::{Clipped, Selection};
use crate::{DistanceMatrix, Error, Result, SparseDistanceMatrix};

use super::scanner::{Parse, is_separator, is_skipped, line_chunks, parse_numbers, tokens};
use super::window::{count_newlines, for_each_window};

/// Read a condensed lower-triangle distance matrix (ripser's `lower-distance`
/// format): all comma- and/or whitespace-separated numbers in file order,
/// row by row. Blank lines and lines starting with `#` are skipped.
///
/// `threads` is the worker budget for the parse. See `parse_condensed`.
pub fn read_lower_distance_matrix(path: &Path, threads: usize) -> Result<DistanceMatrix> {
    let name = path.display().to_string();
    let mut sink = CondensedSink::new(threads);
    for_each_window(path, threads, |first_line, text| {
        sink.window(&name, first_line, text)
    })?;
    DistanceMatrix::from_condensed(sink.data)
}

/// Give the consumer each complete row, even when it spans text windows.
/// Discard the result of earlier callbacks on error. A later syntax error
/// takes precedence over the shape and value checks.
#[cfg(feature = "cli")]
pub(crate) fn read_lower_rows(
    path: &Path,
    threads: usize,
    mut row: impl FnMut(&mut [f64]),
) -> Result<usize> {
    let name = path.display().to_string();
    let mut parse = Parse::new(threads);
    let mut pending = Vec::new();
    let mut count = 0u128;
    let mut width = 1;
    let mut valid = Ok(());
    let mut complete = |values: &mut [f64]| {
        if valid.is_ok() {
            valid = crate::distances::validate_condensed(values, |i| (count + i as u128) as usize)
                .map(|()| row(values));
        }
        count += values.len() as u128;
    };
    for_each_window(path, 1, |first, text| {
        // An oversized window starts with one line that no worker can split.
        if parse.workers(text) == 1 || text.len() > super::window::WINDOW_BYTES {
            let scan = scan_condensed(text, |value| {
                pending.push(value);
                if pending.len() == width {
                    complete(&mut pending);
                    pending.clear();
                    width += 1;
                }
            });
            return line_count(&name, first, scan);
        }
        let (chunks, lines) = scan_chunks(&mut parse, &name, first, text, numeric_chunk)?;
        for mut chunk in chunks {
            complete_rows(&mut chunk, &mut pending, &mut width, &mut complete);
        }
        Ok(lines)
    })?;
    let total = usize::try_from(count + pending.len() as u128)
        .map_err(|_| Error::InvalidInput("too many condensed distances".into()))?;
    let n = crate::distances::condensed_size(total)?;
    valid?;
    Ok(n)
}

// Pass complete rows in place. Only a row crossing a chunk needs a copy.
#[cfg(feature = "cli")]
fn complete_rows(
    mut chunk: &mut [f64],
    pending: &mut Vec<f64>,
    width: &mut usize,
    complete: &mut impl FnMut(&mut [f64]),
) {
    while !chunk.is_empty() {
        let need = *width - pending.len();
        if chunk.len() < need {
            pending.extend_from_slice(chunk);
            break;
        }
        let (part, rest) = chunk.split_at_mut(need);
        if pending.is_empty() {
            complete(part);
        } else {
            pending.extend_from_slice(part);
            complete(pending);
            pending.clear();
        }
        *width += 1;
        chunk = rest;
    }
}

#[cfg(feature = "cli")]
pub(crate) enum LowerInput {
    Full(DistanceMatrix),
    Packed(Clipped),
}

#[cfg(feature = "cli")]
impl LowerInput {
    pub(crate) fn len(&self) -> usize {
        use crate::distances::LowerTriangle;
        match self {
            Self::Full(matrix) => matrix.len(),
            Self::Packed(matrix) => matrix.len(),
        }
    }
}

/// Keep one text window for a clipped input. The sample chooses the layout
/// only. The scanner still checks every token in source order.
#[cfg(feature = "cli")]
pub(crate) fn read_lower(path: &Path, threads: usize, cutoff: Option<f64>) -> Result<LowerInput> {
    let Some(cutoff) = cutoff.filter(|t| t.is_finite() && *t >= 0.0) else {
        return read_lower_distance_matrix(path, threads).map(LowerInput::Full);
    };
    let name = path.display().to_string();
    let mut sink = CondensedSink::new(threads);
    let mut packed = None;
    let mut next_check = 1024;
    for_each_window(path, 1, |first, text| {
        if packed.is_none() && sink.data.is_empty() && sparse_sample(text, cutoff) {
            packed = Some(Selection::new(cutoff));
        }
        if let Some(data) = &mut packed {
            return pack_window(&mut sink.parse, &name, first, text, data);
        }
        let lines = sink.window(&name, first, text)?;
        let len = sink.data.len();
        // A dense group can fill the sample. Recheck after each doubling
        // so that the total number of entries inspected stays below 2 * len.
        if len >= next_check {
            next_check = len.saturating_mul(2);
            if sink.data.iter().filter(|&&d| d <= cutoff).count() <= len / 3 {
                packed = Some(Selection::from_prefix(
                    cutoff,
                    std::mem::take(&mut sink.data),
                ));
            }
        }
        Ok(lines)
    })?;
    match packed {
        Some(data) => data.finish().map(LowerInput::Packed),
        None => DistanceMatrix::from_condensed(sink.data).map(LowerInput::Full),
    }
}

// Above one third, H1 can select compact storage and undo the packing.
#[cfg(feature = "cli")]
fn sparse_sample(text: &str, cutoff: f64) -> bool {
    const SAMPLE: usize = 512;
    let (seen, kept) = text
        .lines()
        .filter(|line| !is_skipped(line))
        .flat_map(tokens)
        .take(SAMPLE)
        .filter_map(|s| s.parse::<f64>().ok())
        .fold((0, 0), |(seen, kept), d| {
            (seen + 1, kept + usize::from(d <= cutoff))
        });
    seen == SAMPLE && 3 * kept <= SAMPLE
}

#[cfg(feature = "cli")]
fn pack_window(
    parse: &mut Parse,
    name: &str,
    first: usize,
    text: &str,
    data: &mut Selection,
) -> Result<usize> {
    if parse.workers(text) == 1 {
        let scan = scan_condensed(text, |v| data.push(v));
        return line_count(name, first, scan);
    }
    let (parts, lines) = scan_chunks(parse, name, first, text, |chunk| {
        let mut part = data.empty_chunk();
        let scan = scan_condensed(chunk, |v| part.push(v));
        (part, scan)
    })?;
    for part in parts {
        data.append(part)?;
    }
    Ok(lines)
}

/// Parse the numbers of a condensed lower-triangle distance matrix from
/// `text`, in file order, in the format `read_lower_distance_matrix` reads.
/// `name` prefixes every error message; a reader passes the file path.
///
/// `threads` is the worker budget for the parse. The numbers and the error
/// message do not depend on the worker count. A file that holds all its
/// numbers on one line stays serial, because a chunk ends at a newline.
pub fn parse_condensed(name: &str, text: &str, threads: usize) -> Result<Vec<f64>> {
    let mut sink = CondensedSink::new(threads);
    sink.window(name, 1, text)?;
    Ok(sink.data)
}

/// The numbers gathered from the windows of one condensed input.
pub(super) struct CondensedSink {
    pub(super) parse: Parse,
    pub(super) data: Vec<f64>,
}

impl CondensedSink {
    pub(super) fn new(threads: usize) -> Self {
        Self {
            parse: Parse::new(threads),
            data: Vec::new(),
        }
    }

    pub(super) fn window(&mut self, name: &str, first_line: usize, text: &str) -> Result<usize> {
        if self.parse.workers(text) == 1 {
            let scan = append_condensed(text, &mut self.data);
            return line_count(name, first_line, scan);
        }
        let (chunks, lines) = scan_chunks(&mut self.parse, name, first_line, text, numeric_chunk)?;
        append_chunks(&mut self.data, chunks);
        Ok(lines)
    }
}

fn append_chunks<T>(data: &mut Vec<T>, chunks: Vec<Vec<T>>) {
    let mut chunks = chunks.into_iter();
    if data.is_empty() {
        *data = chunks.next().unwrap_or_default();
    }
    data.reserve(chunks.as_slice().iter().map(Vec::len).sum());
    for mut chunk in chunks {
        data.append(&mut chunk);
    }
}

type Scan<'a> = std::result::Result<usize, (usize, &'a str)>;

// The first failing token in a chunk has a local line index. Translating
// it after parsing avoids a separate pass to count newlines.
fn line_count(name: &str, first: usize, scan: Scan<'_>) -> Result<usize> {
    scan.map_err(|(i, token)| {
        let line = first + i;
        Error::InvalidInput(format!("{name}:{line}: not a number: {token:?}"))
    })
}

fn scan_chunks<'a, T: Send>(
    parse: &mut Parse,
    name: &str,
    first: usize,
    text: &'a str,
    scan: impl Fn(&'a str) -> (T, Scan<'a>) + Send + Sync,
) -> Result<(Vec<T>, usize)> {
    let chunks = line_chunks(text, parse.workers(text));
    let mut lines = 0;
    let values = parse
        .map_chunks(chunks, scan)
        .into_iter()
        .map(|(part, result)| {
            lines += line_count(name, first + lines, result)?;
            Ok(part)
        })
        .collect::<Result<_>>()?;
    Ok((values, lines))
}

fn numeric_chunk(text: &str) -> (Vec<f64>, Scan<'_>) {
    let mut values = Vec::new();
    let scan = append_condensed(text, &mut values);
    (values, scan)
}

fn append_condensed<'a>(text: &'a str, data: &mut Vec<f64>) -> Scan<'a> {
    data.reserve(text.len() / 12);
    scan_condensed(text, |v| data.push(v))
}

fn scan_condensed(text: &str, mut push: impl FnMut(f64)) -> Scan<'_> {
    let mut rows = 0;
    for line in text.lines() {
        if !is_skipped(line) {
            parse_numbers(line, &mut push).map_err(|t| (rows, t))?;
        }
        rows += 1;
    }
    Ok(rows - usize::from(!text.is_empty() && !text.ends_with('\n')))
}

/// Parse a decimal vertex index at `bytes[i..]` on an ASCII line. Returns the
/// index and the position after it, or `None` if no digits start there or
/// the value overflows.
fn parse_index(bytes: &[u8], mut i: usize) -> Option<(usize, usize)> {
    let start = i;
    let mut value = 0usize;
    while i < bytes.len() && bytes[i].is_ascii_digit() {
        value = value
            .checked_mul(10)?
            .checked_add(usize::from(bytes[i] - b'0'))?;
        i += 1;
    }
    (i > start && (i == bytes.len() || is_separator(bytes[i]))).then_some((value, i))
}

/// Read a sparse distance matrix (ripser's `sparse` format): one `i j d`
/// triplet per line, separated by commas and/or whitespace. The number of
/// points is one more than the largest vertex index seen. Blank lines and
/// lines starting with `#` are skipped.
///
/// `threads` is the worker budget for the parse. See `parse_triplets`.
pub fn read_sparse_matrix(path: &Path, threads: usize) -> Result<SparseDistanceMatrix> {
    let (n, triplets) = read_sparse_entries(path, threads, None, usize::MAX)?;
    SparseDistanceMatrix::from_triplets(n, &triplets)
}

pub(crate) fn read_sparse_entries(
    path: &Path,
    threads: usize,
    vertex_count: Option<usize>,
    max_vertices: usize,
) -> Result<(usize, Vec<Triplet>)> {
    let name = path.display().to_string();
    let mut sink = TripletSink::new(threads);
    for_each_window(path, threads, |first_line, text| {
        sink.window(&name, first_line, text)
    })?;
    let n = vertex_count.unwrap_or(sink.n);
    if n < sink.n {
        return Err(Error::InvalidInput(format!(
            "{name}: vertex index {} requires at least {} vertices",
            sink.n - 1,
            sink.n
        )));
    }
    if n > max_vertices {
        return Err(Error::InvalidInput(format!(
            "{name}: inferred vertex count {n} exceeds the limit of {max_vertices} vertices"
        )));
    }
    Ok((n, sink.triplets))
}

/// One `i j d` line of a sparse matrix file: two vertex indices and a distance.
pub type Triplet = (usize, usize, f64);

/// Parse `i j d` triplets from `text`, in the format `read_sparse_matrix`
/// reads. Returns the vertex count (one more than the largest index seen)
/// and the triplets in file order. `name` prefixes every error message; a
/// reader passes the file path.
///
/// `threads` is the worker budget for the parse. The triplets and the error
/// message do not depend on the worker count.
pub fn parse_triplets(name: &str, text: &str, threads: usize) -> Result<(usize, Vec<Triplet>)> {
    let mut sink = TripletSink::new(threads);
    sink.window(name, 1, text)?;
    Ok((sink.n, sink.triplets))
}

/// The triplets gathered from the windows of one sparse input.
pub(super) struct TripletSink {
    pub(super) parse: Parse,
    pub(super) n: usize,
    pub(super) triplets: Vec<Triplet>,
}

impl TripletSink {
    pub(super) fn new(threads: usize) -> Self {
        Self {
            parse: Parse::new(threads),
            n: 0,
            triplets: Vec::new(),
        }
    }

    pub(super) fn window(&mut self, name: &str, first_line: usize, text: &str) -> Result<usize> {
        if self.parse.workers(text) == 1 {
            let newlines = count_newlines(text.as_bytes());
            let rows = newlines + usize::from(!text.ends_with('\n'));
            // Each triplet needs six bytes except for an optional final newline.
            self.triplets.reserve(rows.min(text.len().div_ceil(6)));
            let n = append_triplets(name, first_line, text, &mut self.triplets)?;
            self.n = self.n.max(n);
            return Ok(newlines);
        }
        let (chunks, newlines) = self.parse.map(text, first_line, |first, chunk| {
            let mut triplets = Vec::with_capacity(chunk.len() / 24);
            let n = append_triplets(name, first, chunk, &mut triplets)?;
            Ok::<_, Error>((n, triplets))
        });
        let triplets = chunks.into_iter().map(|chunk| {
            let (n, triplets) = chunk?;
            self.n = self.n.max(n);
            Ok(triplets)
        });
        append_chunks(&mut self.triplets, triplets.collect::<Result<_>>()?);
        Ok(newlines)
    }
}

fn append_triplets(
    name: &str,
    first_line: usize,
    text: &str,
    triplets: &mut Vec<Triplet>,
) -> Result<usize> {
    let mut n = 0usize;
    for (idx, line) in text.lines().enumerate() {
        let lineno = first_line + idx;
        if is_skipped(line) {
            continue;
        }
        let (i, j, d) = parse_triplet(line)
            .ok_or(())
            .or_else(|()| parse_triplet_slow(name, lineno, line))?;
        if i == usize::MAX || j == usize::MAX {
            return Err(Error::InvalidInput(format!(
                "{name}:{lineno}: vertex index out of range"
            )));
        }
        n = n.max(i + 1).max(j + 1);
        triplets.push((i, j, d));
    }
    Ok(n)
}

/// The byte-scanning triplet parser. `None` sends the line to the slow
/// parser, which either accepts it (a non-ASCII separator) or names the
/// field that failed.
fn parse_triplet(line: &str) -> Option<(usize, usize, f64)> {
    if !line.is_ascii() {
        return None;
    }
    let bytes = line.as_bytes();
    let n = bytes.len();
    let skip = |mut i: usize| {
        while i < n && is_separator(bytes[i]) {
            i += 1;
        }
        i
    };
    let (i, pos) = parse_index(bytes, skip(0))?;
    let (j, pos) = parse_index(bytes, skip(pos))?;
    let pos = skip(pos);
    let (d, used) = fast_float2::parse_partial::<f64, _>(&bytes[pos..]).ok()?;
    let pos = pos + used;
    if pos < n && !is_separator(bytes[pos]) {
        return None;
    }
    (skip(pos) == n).then_some((i, j, d))
}

fn parse_triplet_slow(name: &str, lineno: usize, line: &str) -> Result<(usize, usize, f64)> {
    let fields: Vec<&str> = tokens(line).collect();
    if fields.len() != 3 {
        return Err(Error::InvalidInput(format!(
            "{name}:{lineno}: expected 'i j d', got {} fields",
            fields.len()
        )));
    }
    let parse_vertex = |t: &str| {
        t.parse::<usize>()
            .map_err(|_| Error::InvalidInput(format!("{name}:{lineno}: not a vertex index: {t:?}")))
    };
    let i = parse_vertex(fields[0])?;
    let j = parse_vertex(fields[1])?;
    let d = fields[2].parse::<f64>().map_err(|_| {
        Error::InvalidInput(format!("{name}:{lineno}: not a number: {:?}", fields[2]))
    })?;
    Ok((i, j, d))
}
