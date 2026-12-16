use std::path::Path;

#[cfg(feature = "cli")]
use crate::distances::FlatPoints;
use crate::{Error, Result};

use super::scanner::{Parse, is_skipped, parse_numbers};
use super::window::for_each_window;

/// Read a point cloud with one point per line.
///
/// Commas and whitespace separate coordinates. A point may end with one
/// comma. A leading comma or an empty field between commas is an error.
/// All points must have the same dimension. The reader skips blank lines,
/// lines with only separators, and lines starting with `#`.
///
/// `threads` is the worker budget for the parse. See `parse_point_cloud`.
pub fn read_point_cloud(path: &Path, threads: usize) -> Result<Vec<Vec<f64>>> {
    Ok(read_points(path, threads)?.points)
}

#[cfg(feature = "cli")]
pub(crate) fn read_flat_point_cloud(path: &Path, threads: usize) -> Result<FlatPoints<'static>> {
    let sink = read_points::<f64>(path, threads)?;
    // Syntax and width errors anywhere in the file precede non-finite coordinates.
    FlatPoints::from_data(sink.points.into(), sink.width.unwrap_or(0))
}

fn read_points<T: PointEntry>(path: &Path, threads: usize) -> Result<PointSink<T>> {
    let name = path.display().to_string();
    let mut sink = PointSink::new(threads);
    for_each_window(path, threads, |first_line, text| {
        sink.window(&name, first_line, text)
    })?;
    Ok(sink)
}

/// Parse a point cloud from `text`, in the format `read_point_cloud` reads.
/// `name` prefixes every error message; a reader passes the file path.
///
/// `threads` is the worker budget for the parse. With more than one thread
/// and a text of at least one mebibyte, the parse splits into one line
/// chunk per thread. The points and the error message do not depend on the
/// worker count.
pub fn parse_point_cloud(name: &str, text: &str, threads: usize) -> Result<Vec<Vec<f64>>> {
    let mut sink = PointSink::new(threads);
    sink.window(name, 1, text)?;
    Ok(sink.points)
}

type RowWidth<'a> = std::result::Result<usize, &'a str>;

pub(super) trait PointEntry: Sized + Send {
    fn append_row<'a>(points: &mut Vec<Self>, width: usize, line: &'a str) -> RowWidth<'a>;
}

impl PointEntry for Vec<f64> {
    fn append_row<'a>(points: &mut Vec<Self>, width: usize, line: &'a str) -> RowWidth<'a> {
        let mut row = Vec::with_capacity(width);
        parse_numbers(line, |v| row.push(v))?;
        let count = row.len();
        if count != 0 {
            points.push(row);
        }
        Ok(count)
    }
}

#[cfg(feature = "cli")]
impl PointEntry for f64 {
    fn append_row<'a>(points: &mut Vec<Self>, _: usize, line: &'a str) -> RowWidth<'a> {
        let start = points.len();
        parse_numbers(line, |v| points.push(v))?;
        Ok(points.len() - start)
    }
}

pub(super) struct PointSink<T> {
    pub(super) parse: Parse,
    pub(super) points: Vec<T>,
    width: Option<usize>,
}

impl<T: PointEntry> PointSink<T> {
    pub(super) fn new(threads: usize) -> Self {
        Self {
            parse: Parse::new(threads),
            points: Vec::new(),
            width: None,
        }
    }

    pub(super) fn window(&mut self, name: &str, first_line: usize, text: &str) -> Result<usize> {
        let (mut chunks, newlines) = self.parse.map(text, first_line, |first, chunk| {
            PointChunk::<T>::parse(name, first, chunk)
        });
        for chunk in &mut chunks {
            // The first point can disagree with the file width before a later
            // line in the same chunk fails to parse.
            if let Some(width) = chunk.width {
                check_width(name, chunk.first_line, width, &mut self.width)?;
            }
            if let Some(error) = chunk.error.take() {
                return Err(error);
            }
        }
        if self.points.is_empty() {
            self.points = std::mem::take(&mut chunks[0].points);
        }
        let total = chunks.iter().map(|chunk| chunk.points.len()).sum();
        self.points.reserve(total);
        for mut chunk in chunks {
            self.points.append(&mut chunk.points);
        }
        Ok(newlines)
    }
}

struct PointChunk<T> {
    first_line: usize,
    width: Option<usize>,
    points: Vec<T>,
    error: Option<Error>,
}

impl<T: PointEntry> PointChunk<T> {
    fn parse(name: &str, first_line: usize, text: &str) -> Self {
        let mut chunk = Self {
            first_line: 0,
            width: None,
            points: Vec::new(),
            error: None,
        };
        for (idx, line) in text.lines().enumerate() {
            if is_skipped(line) {
                continue;
            }
            if let Err(error) = chunk.row(name, first_line + idx, line) {
                chunk.error = Some(error);
                break;
            }
        }
        chunk
    }

    fn row(&mut self, name: &str, lineno: usize, line: &str) -> Result<()> {
        let width = T::append_row(&mut self.points, self.width.unwrap_or(0), line)
            .map_err(|t| Error::InvalidInput(format!("{name}:{lineno}: not a number: {t:?}")))?;
        if width == 0 {
            return Ok(());
        }
        if line
            .trim_end()
            .split_terminator(',')
            .any(|field| field.trim().is_empty())
        {
            return Err(Error::InvalidInput(format!(
                "{name}:{lineno}: missing coordinate"
            )));
        }
        if self.width.is_none() {
            self.first_line = lineno;
        }
        check_width(name, lineno, width, &mut self.width)
    }
}

fn check_width(name: &str, line: usize, width: usize, expected: &mut Option<usize>) -> Result<()> {
    let expected = expected.get_or_insert(width);
    if *expected != width {
        return Err(Error::InvalidInput(format!(
            "{name}:{line}: point has {width} coordinates, expected {expected}"
        )));
    }
    Ok(())
}
