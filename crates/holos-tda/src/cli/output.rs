//! Stage each command's files before replacing any destination.

use std::collections::BTreeMap;
use std::ffi::OsStr;
use std::fs;
use std::io::{ErrorKind, Write};
use std::path::{Path, PathBuf};

use super::input::invalid_input;
use crate::{Error, Result};

#[derive(Default)]
pub(super) struct OutputSet {
    directories: BTreeMap<PathBuf, PathBuf>,
    files: Vec<(PathBuf, PathBuf)>,
}

impl OutputSet {
    pub(super) fn stage(&mut self, path: &Path, bytes: &[u8]) -> Result<()> {
        let (parent, name) = output_parts(path)?;
        let staging_error =
            |error| Error::Io(format!("cannot stage output {}: {error}", path.display()));
        // Use the destination names in one directory per parent. Exclusive
        // creation also catches aliases on case-insensitive filesystems.
        let directory = self.directory(parent).map_err(staging_error)?;
        let temporary = directory.join(name);
        let mut file = fs::File::create_new(&temporary).map_err(|error| {
            if error.kind() == ErrorKind::AlreadyExists {
                invalid_input("two output paths refer to the same file")
            } else {
                staging_error(error)
            }
        })?;
        self.files.push((temporary, path.to_owned()));
        file.write_all(bytes)
            .and_then(|()| file.sync_all())
            .map_err(staging_error)
    }

    fn directory(&mut self, parent: &Path) -> std::io::Result<&Path> {
        use std::collections::btree_map::Entry;
        let parent = parent.canonicalize()?;
        match self.directories.entry(parent) {
            Entry::Occupied(entry) => Ok(entry.into_mut()),
            Entry::Vacant(entry) => {
                let dir = create_directory(entry.key())?;
                Ok(entry.insert(dir))
            }
        }
    }

    // Each rename is atomic. A later rename can still fail.
    pub(super) fn publish(self) -> Result<()> {
        for (index, (temporary, path)) in self.files.iter().enumerate() {
            fs::rename(temporary, path).map_err(|error| {
                Error::Io(format!(
                    "cannot replace {} after writing {index} of {} outputs: {error}",
                    path.display(),
                    self.files.len()
                ))
            })?;
        }
        Ok(())
    }
}

impl Drop for OutputSet {
    fn drop(&mut self) {
        for (temporary, _) in &self.files {
            let _ = fs::remove_file(temporary);
        }
        for directory in self.directories.values() {
            let _ = fs::remove_dir(directory);
        }
    }
}

fn create_directory(parent: &Path) -> std::io::Result<PathBuf> {
    let mut builder = fs::DirBuilder::new();
    #[cfg(unix)]
    {
        use std::os::unix::fs::DirBuilderExt;
        builder.mode(0o700);
    }
    for nonce in 0..100 {
        let directory = parent.join(format!(".holos-{}-{nonce}", std::process::id()));
        match builder.create(&directory) {
            Ok(()) => return Ok(directory),
            Err(error) if error.kind() == ErrorKind::AlreadyExists => continue,
            Err(error) => return Err(error),
        }
    }
    Err(std::io::Error::other("no free staging directory name"))
}

pub(super) fn write_via_temporary(path: &Path, bytes: &[u8]) -> Result<()> {
    let mut output = OutputSet::default();
    output.stage(path, bytes)?;
    output.publish()
}

fn output_parts(path: &Path) -> crate::Result<(&Path, &OsStr)> {
    let parent = path
        .parent()
        .filter(|parent| !parent.as_os_str().is_empty())
        .unwrap_or(Path::new("."));
    // Path::file_name strips a trailing separator or "/.", but rename does not.
    let name = path
        .file_name()
        .filter(|name| {
            path.as_os_str()
                .as_encoded_bytes()
                .ends_with(name.as_encoded_bytes())
        })
        .ok_or_else(|| {
            crate::Error::InvalidInput(format!("output path {} has no file name", path.display()))
        })?;
    Ok((parent, name))
}

pub(super) fn validate_output_paths<'a>(
    workflow: &str,
    inputs: impl IntoIterator<Item = &'a Path>,
    requested: &[(&str, Option<&Path>)],
) -> crate::Result<()> {
    let mut outputs = BTreeMap::new();
    for &(name, path) in requested {
        let Some(path) = path else { continue };
        let destination = normalize_output_path(path)?;
        if let Some((other, previous)) = outputs.insert(destination, (name, path)) {
            return Err(invalid_input(format!(
                "{workflow} output paths for {other} ({}) and {name} ({}) refer to the same file",
                previous.display(),
                path.display()
            )));
        }
    }
    if !outputs.is_empty() {
        for input in inputs {
            let Ok(source) = input.canonicalize() else {
                continue;
            };
            if let Some((name, _)) = outputs.get(&source) {
                return Err(invalid_input(format!(
                    "{workflow} {name} would overwrite input {}. Choose a different output path",
                    input.display()
                )));
            }
        }
    }
    Ok(())
}

fn normalize_output_path(path: &Path) -> crate::Result<PathBuf> {
    let (parent, name) = output_parts(path)?;
    if path.is_dir() {
        return Err(invalid_input(format!(
            "output {} is a directory",
            path.display()
        )));
    }
    if let Ok(destination) = path.canonicalize() {
        return Ok(destination);
    }
    let directory = parent.canonicalize().map_err(|error| {
        crate::Error::Io(format!(
            "cannot resolve output directory {}: {error}",
            parent.display()
        ))
    })?;
    if !directory.is_dir() {
        return Err(invalid_input(format!(
            "output parent {} is not a directory",
            parent.display()
        )));
    }
    Ok(directory.join(name))
}
